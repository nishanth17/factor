"""Explicit deep continuation after ordinary ECM on a 100-digit lineage."""

import json
from dataclasses import asdict, replace
from hashlib import sha256
from random import Random

from ...execution.allocation import (
    WIDE_100_DESCENDANT_PRETEST,
    ECMAllocation,
    HandoffRequiredError,
    PretestBudget,
)
from ...execution.budget import BudgetExhaustedError
from ...execution.worker_contract import digest
from ..workers import WorkerRun
from .late_child import TIERS
from .late_child_tail import record_extension_progress
from .owner import NativeECM

VERSION = "reference-native-wide-100-descendant-v1"
STREAM = "natural100-wide-ecm-suffix-r1"
BOUNDS = (80_000, 130_000_000)
GEOMETRY = (30_030, 2160)
CODEC = "rns"
STAGE_ONE = "prac-arm64"
CURVES, WORKERS = 8, 4


def matches(n, original, tiers):
    """Select only proper odd descendants within the measured schedule."""
    return (
        10**99 <= abs(original) < 10**100
        and 10**71 <= n < abs(original)
        and n & 1
        and tiers == TIERS
    )


def _sigmas(n, seed, lineage):
    """Preserve the independent ordered sample from the measured recipe."""
    original = int(lineage.split("/", 1)[0])
    encoded = json.dumps([STREAM, abs(original), seed, n]).encode()
    generator = Random(int.from_bytes(sha256(encoded).digest()))
    return tuple(generator.sample(range(6, 2**62), CURVES))


def _resume(checkpoint, identity, budget, grant_mode):
    payload = checkpoint.get("payload")
    if (
        checkpoint.get("version") != VERSION
        or not isinstance(payload, dict)
        or set(payload) != {"identity", "grant", "prefix_build", "search"}
        or payload["identity"] != identity
        or checkpoint.get("digest") != digest(payload)
        or payload["search"] is not None
        and not isinstance(payload["search"], dict)
        or payload["prefix_build"] is not None
        and (
            not isinstance(payload["prefix_build"], str)
            or len(payload["prefix_build"]) != 64
        )
    ):
        raise ValueError("invalid wide descendant ECM checkpoint")

    # The stored pretest ceilings are absolute on the restored root ledger.
    # Recreating relative limits here would grant more ECM on each resume.
    grant = payload["grant"]
    budget = restore_grant(budget, grant, grant_mode)
    return budget, grant, payload["prefix_build"], payload["search"]


def restore_grant(budget, grant, mode):
    """Apply the saved absolute ceilings to the current root ledger."""
    if grant is not None:
        if not isinstance(grant, dict) or grant.get("mode") != mode:
            raise ValueError("invalid wide descendant ECM grant")
        try:
            policy = ECMAllocation(**grant)
        except TypeError as error:
            raise ValueError("invalid wide descendant ECM grant") from error
        if isinstance(budget, PretestBudget):
            budget = budget.budget
        budget = PretestBudget(budget, policy, fallback=True)
    elif isinstance(budget, PretestBudget):
        budget = budget.budget
    return budget


def _save(identity, grant, prefix_build, search):
    payload = dict(
        identity=identity,
        grant=grant,
        prefix_build=prefix_build,
        search=search,
    )
    return dict(version=VERSION, payload=payload, digest=digest(payload))


def saved_prefix(config, prefix_build):
    """Keep completed ordinary tiers visible without charging them again."""
    return dict(
        requested=config.ecm_kernel,
        backend="reference-native",
        implementation="reference-native",
        topology="threads",
        workers=WORKERS,
        actual_workers=0,
        discarded_actions=0,
        native_entries=0,
        build={"library_sha256": prefix_build},
        stage_one=STAGE_ONE,
        tier_decisions=[
            dict(
                tier=i,
                b1=b1,
                b2=b2,
                quota=quota,
                completed=quota,
                progress="saved",
            )
            for i, (b1, b2, quota) in enumerate(TIERS)
        ],
    )


def extension_receipt():
    return dict(
        b1=BOUNDS[0],
        b2=BOUNDS[1],
        quota=CURVES,
        stage_one=STAGE_ONE,
        polynomial=[*GEOMETRY, CODEC],
        mathematical_stream=STREAM,
    )


def run(
    n,
    *,
    config,
    budget,
    lineage,
    checkpoint,
    reference,
    include,
    _image=None,
    _grant_mode=WIDE_100_DESCENDANT_PRETEST,
):
    """Run the original executor and, on full exhaustion, one seeded batch."""
    identity = digest(
        [VERSION, n, lineage, reference.identity, config.ecm_tiers]
    )
    prefix_build, search = None, None
    grant = (
        asdict(budget.policy) if isinstance(budget, PretestBudget) else None
    )
    if checkpoint is not None:
        budget, grant, prefix_build, search = _resume(
            checkpoint, identity, budget, _grant_mode
        )

    if prefix_build is None:
        prefix = reference.run(
            n, config=config, budget=budget, lineage=lineage, checkpoint=search
        )
        if prefix.checkpoint:
            return replace(
                prefix,
                checkpoint=_save(identity, grant, None, prefix.checkpoint),
            )
        if (
            not include
            or prefix.reason != "curves_exhausted"
            or prefix.resource_stop
        ):
            return prefix

        execution = prefix.stats["ecm_execution"]
        prefix_build = execution["build"]["library_sha256"]
        search = None
    else:
        # Native owners have closed. Only this invocation's work belongs
        # in the counters, while the paid prefix stays visible in the receipt.
        execution = saved_prefix(config, prefix_build)

    execution["reason"] = _grant_mode
    extension = extension_receipt()
    execution["extension"] = extension
    stats = {"ecm_execution": execution}
    factor, saved = None, None
    before = budget.used

    image_options = {} if _image is None else {"_image": _image}
    try:
        with NativeECM(
            *BOUNDS,
            budget,
            workers=WORKERS,
            stage_one=STAGE_ONE,
            polynomial=GEOMETRY,
            polynomial_codec=CODEC,
            polynomial_extension="dickson-3",
            **image_options,
        ) as owner:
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
        record_extension_progress(execution, extension, owner, result)
    except HandoffRequiredError as error:
        reason = extension["progress"] = str(error)
        stats["pretest_handoff"] = True
    except BudgetExhaustedError as error:
        reason = str(error)
        extension["progress"] = "stopped-before-search"

    if reason not in ("factor", "curves_exhausted") and not stats.get(
        "pretest_handoff"
    ):
        saved = _save(identity, grant, prefix_build, search)
    extension["incurred_actions"] = budget.used - before
    return WorkerRun(factor, reason, saved, stats, budget.stop)
