"""An independent Suyama wave for descendants without a SIQS recipe."""

import json
from dataclasses import asdict, replace
from hashlib import sha256
from random import Random

from ...execution.allocation import (
    WIDE_100_DESCENDANT_FOLLOWUP,
    HandoffRequiredError,
    PretestBudget,
)
from ...execution.budget import BudgetExhaustedError
from ...execution.worker_contract import digest
from ..workers import WorkerRun
from . import wide_descendant as wide
from .late_child_tail import record_extension_progress
from .owner import NativeECM, _CheckedImage

VERSION = "reference-native-wide-100-descendant-followup-v1"
STREAM = "wide-descendant-next-family-r1"
BOUNDS = (80_000, 73_000_000)
GEOMETRY = (30_030, 2432)
CURVES = 4


def _sigmas(n, seed, lineage):
    """Match the measured follow-up order without reusing the paid starts."""
    original = abs(int(lineage.split("/", 1)[0]))
    encoded = json.dumps([STREAM, original, seed, n]).encode()
    generator = Random(int.from_bytes(sha256(encoded).digest()))
    sigmas = tuple(generator.sample(range(6, 2**62), CURVES))
    if set(sigmas).intersection(wide._sigmas(n, seed, lineage)):
        raise ArithmeticError("wide descendant ECM streams overlap")
    return sigmas


def _save(identity, grant, paid, search):
    payload = dict(identity=identity, grant=grant, paid=paid, search=search)
    return dict(version=VERSION, payload=payload, digest=digest(payload))


def _resume(checkpoint, identity, budget, mode):
    payload = checkpoint.get("payload")
    if (
        checkpoint.get("version") != VERSION
        or not isinstance(payload, dict)
        or set(payload) != {"identity", "grant", "paid", "search"}
        or payload["identity"] != identity
        or checkpoint.get("digest") != digest(payload)
        or payload["search"] is not None
        and not isinstance(payload["search"], dict)
    ):
        raise ValueError("invalid wide descendant follow-up checkpoint")

    paid, search, grant = (payload[k] for k in ("paid", "search", "grant"))
    if paid is None:
        previous = search.get("payload") if search is not None else None
        if (
            not isinstance(previous, dict)
            or "grant" not in previous
            or previous["grant"] != grant
        ):
            raise ValueError("invalid wide descendant follow-up prefix")
    elif (
        not isinstance(paid, dict)
        or set(paid) != {"prefix_build", "wide_build", "saturated"}
        or any(
            not isinstance(paid[key], str) or len(paid[key]) != 64
            for key in ("prefix_build", "wide_build")
        )
        or type(paid["saturated"]) is not int
        or not 0 <= paid["saturated"] <= wide.CURVES
    ):
        raise ValueError("invalid settled wide descendant work")

    budget = wide.restore_grant(budget, grant, mode)
    return budget, grant, paid, search


def _saved_execution(config, paid, mode):
    execution = wide.saved_prefix(config, paid["prefix_build"])
    wide_receipt = wide.extension_receipt()
    wide_receipt.update(
        completed=wide.CURVES,
        saturated=paid["saturated"],
        progress="saved",
        factor_stage=None,
        build={"library_sha256": paid["wide_build"]},
        incurred_actions=0,
    )
    execution.update(reason=mode, extension=wide_receipt)
    return {"ecm_execution": execution}


def run(n, *, config, budget, lineage, checkpoint, reference, include):
    """Preserve the paid eight-start batch before the optional four starts."""
    mode = config.allocation.mode
    options = dict(
        config=config,
        lineage=lineage,
        reference=reference,
        include=include,
        _grant_mode=mode,
    )

    identity = digest(
        [
            VERSION,
            n,
            lineage,
            reference.identity,
            config.ecm_tiers,
            wide.VERSION,
            wide.BOUNDS,
            wide.GEOMETRY,
            wide.CURVES,
            wide.STREAM,
            wide.CODEC,
            wide.STAGE_ONE,
            wide.WORKERS,
            BOUNDS,
            GEOMETRY,
            CURVES,
            STREAM,
        ]
    )
    if mode != WIDE_100_DESCENDANT_FOLLOWUP:
        # Keep the original mode's serialized identity. The short fallback
        # binds its allocation separately even when both ECM plans match.
        identity = digest([identity, mode])
    paid, search = None, None
    grant = (
        asdict(budget.policy) if isinstance(budget, PretestBudget) else None
    )
    if checkpoint is not None:
        budget, grant, paid, search = _resume(
            checkpoint, identity, budget, mode
        )

    with _CheckedImage() as image:
        if paid is None:
            initial = wide.run(
                n, budget=budget, checkpoint=search, _image=image, **options
            )
            if initial.checkpoint is not None:
                return replace(
                    initial,
                    checkpoint=_save(
                        identity, grant, None, initial.checkpoint
                    ),
                )
            if initial.reason != "curves_exhausted" or initial.resource_stop:
                return initial

            stats = initial.stats
            execution = stats["ecm_execution"]
            if execution.get("reason") != mode:
                return initial
            from ...qs.auto import off_anchor_siqs_child

            original = int(lineage.split("/", 1)[0])
            if off_anchor_siqs_child(n, original, mode):
                return initial

            extension = execution["extension"]
            paid = dict(
                prefix_build=execution["build"]["library_sha256"],
                wide_build=extension["build"]["library_sha256"],
                saturated=extension["saturated"],
            )
            search = None
        else:
            stats = _saved_execution(config, paid, mode)
            execution = stats["ecm_execution"]

        followup = dict(
            b1=BOUNDS[0],
            b2=BOUNDS[1],
            quota=CURVES,
            stage_one=wide.STAGE_ONE,
            polynomial=[*GEOMETRY, wide.CODEC],
            mathematical_stream=STREAM,
        )
        execution["extension"]["followup"] = followup
        before = budget.used
        factor, saved = None, None
        try:
            with NativeECM(
                *BOUNDS,
                budget,
                workers=wide.WORKERS,
                stage_one=wide.STAGE_ONE,
                polynomial=GEOMETRY,
                polynomial_codec=wide.CODEC,
                polynomial_extension="dickson-3",
                _image=image,
            ) as owner:
                if owner.build != paid["wide_build"]:
                    raise ValueError("wide descendant follow-up image changed")
                result = owner.run(
                    n,
                    _sigmas(n, reference.seed, lineage),
                    budget,
                    checkpoint=search,
                )
            factor, reason, search = (
                result.factor,
                result.reason,
                result.checkpoint,
            )
            record_extension_progress(execution, followup, owner, result)
        except HandoffRequiredError as error:
            reason = followup["progress"] = str(error)
            stats["pretest_handoff"] = True
        except BudgetExhaustedError as error:
            reason = str(error)
            followup["progress"] = "stopped-before-search"

        if reason not in ("factor", "curves_exhausted") and not stats.get(
            "pretest_handoff"
        ):
            saved = _save(identity, grant, paid, search)
        followup["incurred_actions"] = budget.used - before
        return WorkerRun(factor, reason, saved, stats, budget.stop)
