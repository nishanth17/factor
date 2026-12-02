"""Run translated Hessian charts and an optional additional Suyama wave."""

import json
from hashlib import sha256
from math import gcd
from random import Random

from ...execution.allocation import HandoffRequiredError
from ...execution.budget import BudgetExhaustedError
from ...execution.resources import RESOURCE_VERSION
from .late_child_tail import (
    GEOMETRY,
    HESSIAN_SUFFIX_STREAM,
    STREAM,
    WORKERS,
    record_extension_progress,
)
from .owner import NativeECM

CATALOGUE_ID = (
    "bd6deaf3e10e462b988aadd4e326a1a45396d0047b6b6ff60ee53cb0c49e4558"
)
SAMPLING = "direct-cubic-family-screen-r1"
QUOTA = 16


def _chart_record(curve, n, width):
    """Use the exact checked denominator order before mapping the chart."""
    saturated = False
    for _, denominator in curve:
        divisor = gcd(denominator, n)
        if 1 < divisor < n:
            return (
                b"\x01\x02" + divisor.to_bytes(width, "big") + bytes(3 * width)
            )
        saturated |= divisor == n
    if saturated:
        return b"\x01\x04" + n.to_bytes(width, "big") + bytes(3 * width)

    x, alpha, beta = (a * pow(b, -1, n) % n for a, b in curve[:3])
    return b"\x01\x01" + b"".join(
        value.to_bytes(width, "big") for value in (x, 1, alpha, beta)
    )


def _prepare(records, n, width, original, seed, budget, *, quota):
    from .hessian_catalogue import CHARTS

    encoded = json.dumps([SAMPLING, "hessian", original, n, seed]).encode(
        "ascii"
    )
    rng = Random(int.from_bytes(sha256(encoded).digest(), "big"))
    charts = rng.sample(CHARTS, QUOTA)
    if quota > QUOTA:
        # Sample the original prefix before drawing any extra charts. A
        # larger direct sample can change which rows occupy the prefix.
        used = set(charts)
        remaining = [curve for curve in CHARTS if curve not in used]
        charts.extend(rng.sample(remaining, quota - QUOTA))
    prepared = len(records) // (2 + 4 * width)
    for curve in charts[prepared:]:
        budget.consume(0)
        records.extend(_chart_record(curve, n, width))
        budget.record_incurred_work(1)


def _restore(saved, size, budget, quota, *, has_suffix):
    if saved is None:
        return "suyama", None, bytearray(), None

    if set(saved) != {"phase", "build", "records", "native", "charges"}:
        raise ValueError("invalid Hessian follow-up checkpoint")
    phase, build, encoded, native, charges = (
        saved[key]
        for key in ("phase", "build", "records", "native", "charges")
    )
    phases = ("suyama", "hessian")
    if has_suffix:
        phases += ("suyama_suffix",)
    if (
        phase not in phases
        or build is not None
        and (not isinstance(build, str) or len(build) != 64)
        or not isinstance(encoded, str)
        or len(encoded) > 2 * size * quota
        or len(encoded) % (2 * size)
        or native is not None
        and (not isinstance(native, dict) or build is None)
        or not isinstance(charges, dict)
        or set(charges) != {"resource_version", "work", "wall", "cpu"}
        or charges["resource_version"] != RESOURCE_VERSION
    ):
        raise ValueError("invalid Hessian follow-up checkpoint")

    records = bytearray.fromhex(encoded)
    if (
        records.hex() != encoded
        or phase != "hessian"
        and records
        or phase == "suyama_suffix"
        and build is None
        or phase == "hessian"
        and (
            build is None
            or native is not None
            and len(records) != size * quota
        )
        or any(
            records[index] != 1 or records[index + 1] not in (1, 2, 4)
            for index in range(0, len(records), size)
        )
    ):
        raise ValueError("invalid Hessian follow-up records")
    budget.restore_charges(
        work=charges["work"], wall=charges["wall"], cpu=charges["cpu"]
    )
    return phase, build, records, native


def run_extension(
    n,
    sigmas,
    budget,
    *,
    original,
    seed,
    quota,
    bounds,
    stage_one,
    codec,
    search,
    execution,
    suffix=(),
):
    """Keep one owner live and save progress in the currently paid phase."""
    width = (n.bit_length() + 7) // 8
    size = 2 + 4 * width
    phase, build, records, native = _restore(
        search, size, budget, quota, has_suffix=bool(suffix)
    )
    before = budget.used
    extension = dict(
        b1=bounds[0],
        b2=bounds[1],
        quota=len(sigmas),
        stage_one=stage_one,
        polynomial=[*GEOMETRY, codec],
        mathematical_stream=STREAM,
    )
    hessian, extra = {}, {}
    hessian_start = before
    suffix_start = before if phase == "suyama_suffix" else None
    if phase != "suyama":
        # All Suyama work belongs to an earlier root-budget epoch.
        extension.update(
            completed=len(sigmas),
            progress="saved",
            build={"library_sha256": build},
        )
    if phase == "suyama_suffix":
        hessian.update(
            completed=quota,
            progress="saved",
            build={"library_sha256": build},
        )
    factor, handoff = None, False
    try:
        with NativeECM(
            *bounds,
            budget,
            workers=WORKERS,
            stage_one=stage_one,
            polynomial=GEOMETRY,
            polynomial_codec=codec,
            polynomial_extension="dickson-3",
        ) as owner:
            if build is not None and owner.build != build:
                raise ValueError("Hessian follow-up native build changed")
            build = owner.build
            if phase == "suyama":
                result = owner.run(n, sigmas, budget, checkpoint=native)
                record_extension_progress(execution, extension, owner, result)
                factor, reason, native = (
                    result.factor,
                    result.reason,
                    result.checkpoint,
                )
                if reason == "curves_exhausted":
                    phase = "hessian"
                    hessian_start = budget.used
            if phase == "hessian":
                # Chart conversion starts only after the primary miss.
                # The immutable packet is retained in the checkpoint once
                # the owner starts publishing its ordered chart suffix.
                if len(records) < size * quota:
                    _prepare(
                        records, n, width, original, seed, budget, quota=quota
                    )
                previous_entries = owner.entries
                result = owner.run_charts(
                    n, bytes(records), budget, checkpoint=native
                )
                record_extension_progress(
                    execution,
                    hessian,
                    owner,
                    result,
                    previous_entries=previous_entries,
                )
                factor, reason, native = (
                    result.factor,
                    result.reason,
                    result.checkpoint,
                )
                if reason == "curves_exhausted" and suffix:
                    phase = "suyama_suffix"
                    suffix_start = budget.used
                    # A settled chart packet has no native state to resume.
                    records.clear()
            if phase == "suyama_suffix":
                previous_entries = owner.entries
                result = owner.run(n, suffix, budget, checkpoint=native)
                record_extension_progress(
                    execution,
                    extra,
                    owner,
                    result,
                    previous_entries=previous_entries,
                )
                factor, reason, native = (
                    result.factor,
                    result.reason,
                    result.checkpoint,
                )
    except HandoffRequiredError as error:
        reason, handoff = str(error), True
    except BudgetExhaustedError as error:
        reason = str(error)

    extension.setdefault("progress", reason)
    extension["incurred_actions"] = budget.used - before
    if phase != "suyama":
        hessian.setdefault("progress", reason)
        hessian_end = budget.used if suffix_start is None else suffix_start
        hessian.update(
            quota=quota,
            prepared=len(records) // size if phase == "hessian" else quota,
            catalogue=CATALOGUE_ID,
            incurred_actions=hessian_end - hessian_start,
        )
        extension["hessian"] = hessian
    if suffix_start is not None:
        extra.setdefault("progress", reason)
        extra.update(
            quota=len(suffix),
            mathematical_stream=HESSIAN_SUFFIX_STREAM,
            incurred_actions=budget.used - suffix_start,
        )
        extension["suyama_suffix"] = extra

    saved = None
    if not handoff and reason not in ("factor", "curves_exhausted"):
        saved = dict(
            phase=phase,
            build=build,
            records=records.hex(),
            native=native,
            charges=budget.charges(),
        )
    return factor, reason, saved, extension, handoff
