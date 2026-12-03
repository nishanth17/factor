"""Opt-in cubic ECM after the ordinary late-child prefix exhausts."""

from random import Random

from ...execution.allocation import (
    DIRECT_SIQS_ECM_MODES,
    LATE_CHILD_REFERENCE_ECM_CANONICAL,
    LATE_CHILD_REFERENCE_ECM_CANONICAL_MODES,
    LATE_CHILD_REFERENCE_ECM_CURSOR_32K,
    LATE_CHILD_REFERENCE_ECM_PACKED_600K_32K,
    LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP,
    LATE_CHILD_REFERENCE_ECM_PACKED_MODES,
    LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24,
    LATE_CHILD_REFERENCE_ECM_PACKED_SPLIT_FOLLOWUP,
    LATE_CHILD_REFERENCE_ECM_PREPARED_600K_32K,
    LATE_CHILD_REFERENCE_ECM_PREPARED_MODES,
    LATE_CHILD_REFERENCE_ECM_PREPARED_WINNING,
    LATE_CHILD_REFERENCE_ECM_SHORT_32K,
    LATE_CHILD_REFERENCE_ECM_SUYAMA_32K,
    LATE_CHILD_REFERENCE_ECM_TAIL,
    LATE_CHILD_REFERENCE_ECM_VECTOR_32K,
)
from ...execution.budget import BudgetExhaustedError
from ...execution.worker_contract import digest
from ..workers import WorkerRun
from . import late_child
from .owner import (
    CANONICAL_PRAC_PROGRAM,
    CURSOR_32K_CODEC,
    PACKED4_PRAC_PROGRAM,
    SHORT_32K_CODEC,
    STRICT600_PRAC_PROGRAM,
    VECTOR4_PRAC_PROGRAM,
    NativeECM,
)

VERSION = "reference-native-late-child-tail-v1"
SUYAMA_32K_VERSION = "reference-native-late-child-suyama-32k-v1"
CANONICAL_VERSION = "reference-native-late-child-canonical-v1"
SHORT_32K_VERSION = "reference-native-late-child-short-32k-v1"
CURSOR_32K_VERSION = "reference-native-late-child-cursor-32k-v1"
VECTOR_32K_VERSION = "reference-native-late-child-vector-32k-v1"
PACKED_600K_32K_VERSION = "reference-native-late-child-packed-600k-32k-v1"
PREPARED_600K_32K_VERSION = "reference-native-late-child-prepared-600k-32k-v1"
PREPARED_WINNING_CUBIC_VERSION = (
    "reference-native-late-child-prepared-winning-cubic-v1"
)
PAIRED24_CUBIC_VERSION = "reference-native-late-child-paired24-cubic-v1"
FOLLOWUP_CUBIC_VERSION = "reference-native-late-child-followup-cubic-v1"
VERSIONS_32K = {
    LATE_CHILD_REFERENCE_ECM_SUYAMA_32K: SUYAMA_32K_VERSION,
    LATE_CHILD_REFERENCE_ECM_CANONICAL: CANONICAL_VERSION,
    LATE_CHILD_REFERENCE_ECM_SHORT_32K: SHORT_32K_VERSION,
    LATE_CHILD_REFERENCE_ECM_CURSOR_32K: CURSOR_32K_VERSION,
    LATE_CHILD_REFERENCE_ECM_VECTOR_32K: VECTOR_32K_VERSION,
    LATE_CHILD_REFERENCE_ECM_PACKED_600K_32K: PACKED_600K_32K_VERSION,
    LATE_CHILD_REFERENCE_ECM_PREPARED_600K_32K: PREPARED_600K_32K_VERSION,
    **dict.fromkeys(DIRECT_SIQS_ECM_MODES, PREPARED_600K_32K_VERSION),
    LATE_CHILD_REFERENCE_ECM_PREPARED_WINNING: PREPARED_WINNING_CUBIC_VERSION,
    LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24: PAIRED24_CUBIC_VERSION,
    LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP: FOLLOWUP_CUBIC_VERSION,
    LATE_CHILD_REFERENCE_ECM_PACKED_SPLIT_FOLLOWUP: (
        "reference-native-late-child-split-followup-cubic-v1"
    ),
}
STREAM = "middle-child-additional-suyama-v1"
FOLLOWUP_STREAM = "direct-cubic-family-mix-r1"
HESSIAN_SUFFIX_STREAM = "direct-cubic-after32-depth-r1"
BOUNDS = (40_000, 3_000_000)
SUYAMA_32K_BOUNDS = (32_000, 3_000_000)
GEOMETRY = (4620, 480)
CODEC = "rns-late-short-montgomery-crt"
CURVES, WORKERS = 16, 8


def tail_sigmas(n, seed, lineage, *, count=CURVES):
    """Reuse the independent assignment stream from the measured tail."""
    generator = Random(int(digest([STREAM, n, seed, lineage]), 16))
    return tuple(generator.randrange(6, 2**63) for _ in range(count))


def followup_sigmas(n, seed, original, previous):
    """Derive the measured independent second wave in its original order."""
    return _draw_sigmas(FOLLOWUP_STREAM, n, seed, original, previous, CURVES)


def hessian_suffix_sigmas(n, seed, original, previous):
    """Keep the measured first 24 starts of the 32-sample suffix draw."""
    return _draw_sigmas(
        HESSIAN_SUFFIX_STREAM, n, seed, original, previous, 32
    )[:24]


def _draw_sigmas(stream, n, seed, original, previous, count):
    generator = Random(int(digest([stream, n, original, seed]), 16))
    occupied = set(previous)
    extra = []
    for sigma in generator.sample(range(6, 2**63), count):
        # Preserve the first wave if a draw repeats one of its parameters.
        # Walking a run of occupied values is bounded by the small quota.
        while sigma in occupied:
            sigma = 6 if sigma == 2**63 - 1 else sigma + 1
        extra.append(sigma)
        occupied.add(sigma)
    return tuple(extra)


def settled_prefix_execution(config, mode, prefix_build):
    """Describe a paid prefix when resuming either later phase."""
    # Only new calls belong in the execution counters after resume.
    prefix_program = "prac-arm64"
    if mode in LATE_CHILD_REFERENCE_ECM_PREPARED_MODES:
        prefix_program = STRICT600_PRAC_PROGRAM
    elif mode in LATE_CHILD_REFERENCE_ECM_PACKED_MODES:
        prefix_program = PACKED4_PRAC_PROGRAM
    elif mode == LATE_CHILD_REFERENCE_ECM_VECTOR_32K:
        prefix_program = VECTOR4_PRAC_PROGRAM
    elif mode in LATE_CHILD_REFERENCE_ECM_CANONICAL_MODES:
        prefix_program = CANONICAL_PRAC_PROGRAM
    execution = dict(
        requested=config.ecm_kernel,
        backend="reference-native",
        implementation="reference-native",
        topology="threads",
        workers=WORKERS,
        actual_workers=0,
        discarded_actions=0,
        native_entries=0,
        build={"library_sha256": prefix_build},
        reason=mode,
        stage_one=prefix_program,
        mathematical_stream="manifest",
        tier_decisions=[
            dict(
                tier=i,
                b1=b1,
                b2=b2,
                quota=quota,
                completed=quota,
                progress="saved",
            )
            for i, (b1, b2, quota) in enumerate(late_child.TIERS)
        ],
    )

    if mode in (
        LATE_CHILD_REFERENCE_ECM_VECTOR_32K,
        *LATE_CHILD_REFERENCE_ECM_PACKED_MODES,
    ):
        execution["tier_decisions"][-1]["paired_wheel"] = 630
    if mode in LATE_CHILD_REFERENCE_ECM_PACKED_MODES:
        _, nominal, actual = late_child.PACKED_STAGE_TWO_BOUNDS[0]
        execution["tier_decisions"][-1].update(
            b2=actual, assignment_b2=nominal
        )
    return execution


def run(n, *, config, budget, seed, lineage, checkpoint):
    """Pay the fixed tail only after the existing prefix fully settles."""
    requested = (
        config.allocation.mode if config.allocation is not None else None
    )
    if requested in VERSIONS_32K:
        if n.bit_length() > 252:
            raise ValueError(
                "the 32K Suyama tail requires an ordinary-width child"
            )
        mode, bounds = requested, SUYAMA_32K_BOUNDS
        version = VERSIONS_32K[mode]
    else:
        mode, version, bounds = LATE_CHILD_REFERENCE_ECM_TAIL, VERSION, BOUNDS

    saved_version = (
        checkpoint.get("version") if isinstance(checkpoint, dict) else None
    )
    tail_resume = saved_version in (VERSION, *VERSIONS_32K.values())
    if tail_resume and saved_version != version:
        raise ValueError("invalid late-child ECM tail checkpoint version")
    search = None
    if not tail_resume:
        prefix = late_child.run(
            n,
            config=config,
            budget=budget,
            seed=seed,
            lineage=lineage,
            checkpoint=checkpoint,
        )
        execution = prefix.stats["ecm_execution"]
        execution["reason"] = mode
        if prefix.reason != "curves_exhausted" or prefix.resource_stop:
            return prefix
        prefix_build = execution["build"]["library_sha256"]

    # Padding restores headroom for four-word point moduli near the radix.
    stage_one = "prac-arm64-padded" if n.bit_length() > 252 else "prac-arm64"
    sigmas = tail_sigmas(n, seed, lineage)
    codec = CODEC
    if mode == LATE_CHILD_REFERENCE_ECM_SHORT_32K:
        codec = SHORT_32K_CODEC
    elif mode in (
        LATE_CHILD_REFERENCE_ECM_CURSOR_32K,
        LATE_CHILD_REFERENCE_ECM_VECTOR_32K,
        *LATE_CHILD_REFERENCE_ECM_PACKED_MODES,
    ):
        codec = CURSOR_32K_CODEC
    identity = digest(
        [
            version,
            n,
            seed,
            lineage,
            bounds,
            GEOMETRY,
            codec,
            stage_one,
            WORKERS,
            sigmas,
        ]
    )
    if tail_resume:
        payload = checkpoint.get("payload")
        if (
            not isinstance(payload, dict)
            or set(payload) != {"identity", "prefix_build", "search"}
            or checkpoint.get("digest") != digest(payload)
            or payload["identity"] != identity
            or not isinstance(payload["prefix_build"], str)
            or len(payload["prefix_build"]) != 64
            or (
                payload["search"] is not None
                and not isinstance(payload["search"], dict)
            )
        ):
            raise ValueError("invalid late-child ECM tail checkpoint")
        prefix_build, search = payload["prefix_build"], payload["search"]
        execution = settled_prefix_execution(config, mode, prefix_build)

    factor, reason, search, extension = run_extension(
        n,
        sigmas,
        budget,
        bounds=bounds,
        stage_one=stage_one,
        codec=codec,
        search=search,
        execution=execution,
    )

    # The prefix is already paid even if opening the tail reached the root
    # limit. Save that boundary with an empty or native-owned search state.
    saved = None
    if reason not in ("factor", "curves_exhausted"):
        payload = dict(
            identity=identity, prefix_build=prefix_build, search=search
        )
        saved = dict(version=version, payload=payload, digest=digest(payload))
    execution["extension"] = extension
    return WorkerRun(
        factor, reason, saved, {"ecm_execution": execution}, budget.stop
    )


def run_extension(
    n, sigmas, budget, *, bounds, stage_one, codec, search, execution
):
    """Run the cubic wave and report its work after releasing the owner."""
    before = budget.used
    extension = dict(
        b1=bounds[0],
        b2=bounds[1],
        quota=len(sigmas),
        stage_one=stage_one,
        polynomial=[*GEOMETRY, codec],
        mathematical_stream=STREAM,
    )
    factor = None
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
            result = owner.run(n, sigmas, budget, checkpoint=search)
            factor, reason, search = (
                result.factor,
                result.reason,
                result.checkpoint,
            )
            record_extension_progress(execution, extension, owner, result)
    except BudgetExhaustedError as error:
        reason = str(error)
        extension["progress"] = "stopped-before-search"

    extension["incurred_actions"] = budget.used - before
    return factor, reason, search, extension


def record_extension_progress(
    execution, extension, owner, result, *, previous_entries=0
):
    """Record the native wave and omit entries charged by a prior wave."""
    execution["native_entries"] += owner.entries - previous_entries
    execution["discarded_actions"] += owner.discarded_actions
    execution["actual_workers"] = max(
        execution["actual_workers"], owner.peak_workers
    )
    extension.update(
        completed=result.completed,
        saturated=result.saturated,
        progress=result.reason,
        factor_stage=result.factor_stage,
        build={"library_sha256": owner.build},
        polynomial_work=owner.polynomial_work,
        discarded_polynomial_work=owner.discarded_polynomial_work,
    )
