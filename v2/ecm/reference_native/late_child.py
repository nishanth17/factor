"""Opt-in reference ECM for the measured late-child schedule."""

from dataclasses import replace

from ...execution.allocation import (
    LATE_CHILD_REFERENCE_ECM,
    LATE_CHILD_REFERENCE_ECM_32K_MODES,
    LATE_CHILD_REFERENCE_ECM_CANONICAL_MODES,
    LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP,
    LATE_CHILD_REFERENCE_ECM_PACKED_MODES,
    LATE_CHILD_REFERENCE_ECM_PACKED_SPLIT_FOLLOWUP,
    LATE_CHILD_REFERENCE_ECM_PADDED,
    LATE_CHILD_REFERENCE_ECM_PREPARED_MODES,
    LATE_CHILD_REFERENCE_ECM_PREPARED_WINNING,
    LATE_CHILD_REFERENCE_ECM_VECTOR_32K,
)

TIERS = ((200, 7_700, 10), (2_000, 81_000, 30), (10_000, 554_000, 100))
PACKED_STAGE_TWO_BOUNDS = ((10_000, 554_000, 600_000),)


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
        PACKED4_PRAC_PROGRAM,
        PADDED_ZERO_WORD_PROGRAM,
        STRICT600_PRAC_PROGRAM,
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
    elif mode in (
        LATE_CHILD_REFERENCE_ECM_VECTOR_32K,
        *LATE_CHILD_REFERENCE_ECM_PACKED_MODES,
    ):
        packed = mode in LATE_CHILD_REFERENCE_ECM_PACKED_MODES
        prepared = mode in LATE_CHILD_REFERENCE_ECM_PREPARED_MODES
        stage_one = PACKED4_PRAC_PROGRAM if packed else VECTOR4_PRAC_PROGRAM
        if prepared:
            stage_one = STRICT600_PRAC_PROGRAM
        executor = ReferenceECMExecutor
        if mode == LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP:
            from .quotient_followup import QuotientFollowupExecutor

            executor = QuotientFollowupExecutor
        elif mode == LATE_CHILD_REFERENCE_ECM_PACKED_SPLIT_FOLLOWUP:
            from .quotient_followup import SplitQuotientFollowupExecutor

            executor = SplitQuotientFollowupExecutor
        elif mode == LATE_CHILD_REFERENCE_ECM_PREPARED_WINNING:
            from .quotient_followup import WinningQuotientFollowupExecutor

            executor = WinningQuotientFollowupExecutor
        engine = executor(
            seed=seed,
            workers=8,
            stage_one=stage_one,
            paired_tiers=((10_000, 554_000, 630),),
            paired_stage_two_bounds=PACKED_STAGE_TWO_BOUNDS if packed else (),
            reuse_checked_image=prepared,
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
    if mode in (
        LATE_CHILD_REFERENCE_ECM_PACKED_SPLIT_FOLLOWUP,
        LATE_CHILD_REFERENCE_ECM_PREPARED_WINNING,
    ):
        # The executor still returns one proper divisor. Carry its known
        # component to the portfolio so it can classify both pieces directly.
        for tier in outcome.stats["ecm_execution"]["tier_decisions"]:
            if probe := tier.get("quotient_followup"):
                extra = probe["attempts"][-1].get("divisor")
                if extra is not None:
                    outcome.stats["settled_split_component"] = extra
                break
    return outcome
