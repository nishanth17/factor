"""Opt-in reference ECM for the measured late-child schedule."""

from dataclasses import replace

from ...execution.allocation import (
    LATE_CHILD_REFERENCE_ECM,
    LATE_CHILD_REFERENCE_ECM_32K_MODES,
    LATE_CHILD_REFERENCE_ECM_CANONICAL_MODES,
    LATE_CHILD_REFERENCE_ECM_PADDED,
    LATE_CHILD_REFERENCE_ECM_VECTOR_32K,
)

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
    from .owner import (
        CANONICAL_PRAC_PROGRAM,
        PADDED_ZERO_WORD_PROGRAM,
        VECTOR4_PRAC_PROGRAM,
    )

    mode = config.allocation.mode if config.allocation is not None else None

    if (
        mode
        in (
            LATE_CHILD_REFERENCE_ECM_PADDED,
            *LATE_CHILD_REFERENCE_ECM_32K_MODES,
        )
        and 253 <= n.bit_length() <= 256
    ):
        engine = ReferenceECMExecutor(
            seed=seed,
            workers=8,
            stage_one=PADDED_ZERO_WORD_PROGRAM,
            paired_tiers=((10_000, 554_000, 630),),
        )
        reason = mode
    elif mode == LATE_CHILD_REFERENCE_ECM_VECTOR_32K:
        engine = ReferenceECMExecutor(
            seed=seed,
            workers=8,
            stage_one=VECTOR4_PRAC_PROGRAM,
            paired_tiers=((10_000, 554_000, 630),),
        )
        reason = mode
    elif mode in LATE_CHILD_REFERENCE_ECM_CANONICAL_MODES:
        engine = ReferenceECMExecutor(
            seed=seed, workers=8, stage_one=CANONICAL_PRAC_PROGRAM
        )
        reason = mode
    else:
        engine = ReferenceECMExecutor(
            seed=seed, workers=8, stage_one="prac-arm64"
        )
        reason = LATE_CHILD_REFERENCE_ECM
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
        reason=reason,
        mathematical_stream="manifest",
    )
    return outcome
