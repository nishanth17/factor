"""Opt-in packed paired waves after the compact cubic ECM tail."""

from ...execution.allocation import (
    LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP,
    LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24,
    LATE_CHILD_REFERENCE_ECM_PACKED_SPLIT_FOLLOWUP,
)
from ...execution.budget import BudgetExhaustedError
from ...execution.worker_contract import digest
from ..workers import WorkerRun
from . import late_child_tail
from .owner import CURSOR_32K_CODEC, PACKED4_PRAC_PROGRAM, NativeECM

VERSION = "reference-native-late-child-paired24-suffix-v1"
VERSIONS = {
    LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24: VERSION,
    LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP: (
        "reference-native-late-child-followup-suffix-v1"
    ),
    LATE_CHILD_REFERENCE_ECM_PACKED_SPLIT_FOLLOWUP: (
        "reference-native-late-child-split-followup-suffix-v1"
    ),
}
BOUNDS = (10_000, 600_000)
WHEEL = 630
CURVES = 24


def _restore(checkpoint, identity):
    payload = checkpoint.get("payload")
    if (
        not isinstance(payload, dict)
        or set(payload)
        != {
            "identity",
            "prefix_build",
            "cubic_build",
            "cubic_saturated",
            "search",
        }
        or checkpoint.get("digest") != digest(payload)
        or payload["identity"] != identity
        or any(
            not isinstance(payload[key], str)
            or len(payload[key]) != 64
            or set(payload[key]) - set("0123456789abcdef")
            for key in ("prefix_build", "cubic_build")
        )
        or type(payload["cubic_saturated"]) is not int
        or not 0 <= payload["cubic_saturated"] <= late_child_tail.CURVES
        or (
            payload["search"] is not None
            and not isinstance(payload["search"], dict)
        )
    ):
        raise ValueError("invalid late-child paired suffix checkpoint")
    return payload


def run(n, *, config, budget, seed, lineage, checkpoint):
    """Close the cubic owner before opening the appended paired search."""
    mode = config.allocation.mode if config.allocation is not None else None
    version = VERSIONS.get(mode)
    if version is None or n.bit_length() > 252:
        raise ValueError("invalid late-child paired suffix allocation")

    saved_version = (
        checkpoint.get("version") if isinstance(checkpoint, dict) else None
    )
    resumed = saved_version in VERSIONS.values()
    if resumed and saved_version != version:
        raise ValueError("invalid late-child paired suffix checkpoint version")
    if not resumed:
        cubic = late_child_tail.run(
            n,
            config=config,
            budget=budget,
            seed=seed,
            lineage=lineage,
            checkpoint=checkpoint,
        )
        if cubic.reason != "curves_exhausted" or cubic.resource_stop:
            return cubic
        execution = cubic.stats["ecm_execution"]
        prefix_build = execution["build"]["library_sha256"]
        cubic_build = execution["extension"]["build"]["library_sha256"]
        cubic_saturated = execution["extension"]["saturated"]
        search = None

    # Keep the tested order. The paired pass uses positions 17 through 40
    # after the original sixteen cubic assignments have been settled.
    offset = late_child_tail.CURVES
    workers = late_child_tail.WORKERS
    sigmas = late_child_tail.tail_sigmas(
        n, seed, lineage, count=offset + CURVES
    )[offset:]
    identity = digest(
        [version, n, seed, lineage, BOUNDS, WHEEL, workers, offset, sigmas]
    )
    if resumed:
        payload = _restore(checkpoint, identity)
        prefix_build = payload["prefix_build"]
        cubic_build = payload["cubic_build"]
        cubic_saturated = payload["cubic_saturated"]
        search = payload["search"]
        execution = late_child_tail.settled_prefix_execution(
            config, mode, prefix_build
        )
        b1, b2 = late_child_tail.SUYAMA_32K_BOUNDS
        execution["extension"] = dict(
            b1=b1,
            b2=b2,
            quota=offset,
            completed=offset,
            saturated=cubic_saturated,
            stage_one="prac-arm64",
            polynomial=[*late_child_tail.GEOMETRY, CURSOR_32K_CODEC],
            mathematical_stream=late_child_tail.STREAM,
            progress="saved",
            factor_stage=None,
            build={"library_sha256": cubic_build},
            incurred_actions=0,
            polynomial_work=0,
            discarded_polynomial_work=0,
        )

    before = budget.used
    suffix = dict(
        b1=BOUNDS[0],
        b2=BOUNDS[1],
        quota=CURVES,
        offset=offset,
        paired_wheel=WHEEL,
        stage_one=PACKED4_PRAC_PROGRAM,
        mathematical_stream=late_child_tail.STREAM,
    )
    factor = None
    try:
        with NativeECM(
            *BOUNDS,
            budget,
            workers=workers,
            paired_wheel=WHEEL,
            stage_one=PACKED4_PRAC_PROGRAM,
        ) as owner:
            if owner.build != prefix_build:
                raise ValueError("late-child packed ECM build changed")
            result = owner.run(n, sigmas, budget, checkpoint=search)
            factor, reason, search = (
                result.factor,
                result.reason,
                result.checkpoint,
            )
            execution["native_entries"] += owner.entries
            execution["discarded_actions"] += owner.discarded_actions
            execution["actual_workers"] = max(
                execution["actual_workers"], owner.peak_workers
            )
            suffix.update(
                completed=result.completed,
                saturated=result.saturated,
                progress=reason,
                factor_stage=result.factor_stage,
                build={"library_sha256": owner.build},
            )
    except BudgetExhaustedError as error:
        reason = str(error)
        suffix["progress"] = "stopped-before-search"

    saved = None
    if reason not in ("factor", "curves_exhausted"):
        payload = dict(
            identity=identity,
            prefix_build=prefix_build,
            cubic_build=cubic_build,
            cubic_saturated=cubic_saturated,
            search=search,
        )
        saved = dict(version=version, payload=payload, digest=digest(payload))
    suffix["incurred_actions"] = budget.used - before
    execution["paired_suffix"] = suffix
    return WorkerRun(
        factor, reason, saved, {"ecm_execution": execution}, budget.stop
    )
