"""Opt-in reference ECM for the measured late-child schedule."""

from dataclasses import replace

from ...execution.allocation import LATE_CHILD_REFERENCE_ECM

TIERS = ((200, 7_700, 10), (2_000, 81_000, 30), (10_000, 554_000, 100))


def matches(n, original, tiers):
    """Keep routing within the measured parent, child and numerical range."""
    return (
        10**79 <= abs(original) < 10**80
        and 10**71 <= n < 10**77
        and n & 1
        and tiers == TIERS
    )


def run(n, *, config, budget, seed, lineage, checkpoint):
    """Reuse the owner's manifest seed and close each tier before returning."""
    from .executor import ReferenceECMExecutor

    engine = ReferenceECMExecutor(seed=seed, workers=8, stage_one="prac-arm64")
    # Manifest removes the execution kernel from the curve identity. The
    # complete tiers and lineage stay intact, including on a budget resume.
    outcome = engine.run(
        n,
        config=replace(config, ecm_kernel="python"),
        budget=budget,
        lineage=lineage,
        checkpoint=checkpoint,
    )
    outcome.stats["ecm_execution"].update(
        requested=config.ecm_kernel,
        reason=LATE_CHILD_REFERENCE_ECM,
        mathematical_stream="manifest",
    )
    return outcome
