"""Opt-in reference ECM at the measured 64–69-digit handoff."""

from dataclasses import replace

from ...execution.allocation import PretestBudget
from ...execution.worker_contract import digest, integer
from .executor import ReferenceECMExecutor

TIERS = ((200, 7_700, 6), (80_000, 13_000_000, 24))
GEOMETRY = (*TIERS[1][:2], 6_930, 720, "rns")
SHORT_TRANSFORM_BYTES = 28
SHORT_TRANSFORM_CODEC = "rns-short-montgomery-crt"
VERSION = "reference-native-portfolio-sized-child-v1"


def is_checkpoint(checkpoint):
    return (
        isinstance(checkpoint, dict) and checkpoint.get("version") == VERSION
    )


def run(n, *, config, budget, lineage, checkpoint, reference, allowance):
    """Keep the borrowed executor exclusive during the scoped native run."""
    if not reference.lock.acquire(blocking=False):
        raise RuntimeError("reference ECM executor is active")
    try:
        if reference.identity != reference._identity():
            raise ValueError("reference ECM executor configuration changed")

        geometry = GEOMETRY
        if (
            reference.sized_child_short_transforms
            and (n.bit_length() + 7) // 8 == SHORT_TRANSFORM_BYTES
        ):
            geometry = (*GEOMETRY[:-1], SHORT_TRANSFORM_CODEC)
        return _run(
            n,
            config=config,
            budget=budget,
            lineage=lineage,
            checkpoint=checkpoint,
            seed=reference.seed,
            allowance=allowance,
            geometry=geometry,
            paired_in_polynomial_image=reference.paired_in_polynomial_image,
        )
    finally:
        reference.lock.release()


def _run(
    n,
    *,
    config,
    budget,
    lineage,
    checkpoint,
    seed,
    allowance,
    geometry,
    paired_in_polynomial_image,
):
    """Keep the selected native stream and its remaining cofactor allowance."""
    before = budget.used
    assignment = digest(
        [VERSION, seed, lineage, n, TIERS, geometry, allowance]
    )
    if checkpoint is None:
        remaining = min(allowance, budget.policy.pretest_work - before)
        search = None
    else:
        payload = (
            checkpoint.get("payload") if is_checkpoint(checkpoint) else None
        )
        if (
            not isinstance(payload, dict)
            or set(payload) != {"assignment", "remaining", "search"}
            or payload["assignment"] != assignment
            or not isinstance(payload["search"], dict)
            or checkpoint.get("digest") != digest(payload)
        ):
            raise ValueError("invalid sized child ECM checkpoint")
        remaining = integer(
            payload["remaining"], "remaining ECM work", 0, allowance
        )
        search = payload["search"]
        # The outer snapshot's decode is charged to the portfolio. Only
        # ECM preparation, restoration and search use the saved child grant.
        policy = replace(
            config.allocation,
            pretest_work=before + remaining,
            pretest_seconds=None,
            pretest_cpu_seconds=None,
        )
        budget = PretestBudget(budget, policy, fallback=True)

    executor = ReferenceECMExecutor(
        seed=seed,
        stage_one="prac-arm64",
        polynomial_tiers=(geometry,),
        polynomial_extension="dickson-3",
        paired_in_polynomial_image=paired_in_polynomial_image,
    )
    outcome = executor.run(
        n,
        config=replace(config, ecm_tiers=TIERS),
        budget=budget,
        lineage=lineage,
        checkpoint=search,
    )
    if outcome.checkpoint:
        payload = dict(
            assignment=assignment,
            remaining=max(0, remaining - (budget.used - before)),
            search=outcome.checkpoint,
        )
        return replace(
            outcome,
            checkpoint=dict(
                version=VERSION,
                payload=payload,
                digest=digest(payload),
            ),
        )
    return outcome
