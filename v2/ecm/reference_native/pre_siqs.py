"""Opt-in paired and cubic ECM at the direct native SIQS handoff."""

from dataclasses import replace

from ...execution.allocation import (
    DIRECT_SIQS_ECM_CUBIC,
    DIRECT_SIQS_ECM_CUBIC_RNS33,
    DIRECT_SIQS_ECM_CUBIC_RNS33_32_CURVES,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA_SIQS70,
    DIRECT_SIQS_ECM_SUYAMA_SUFFIX_MODES,
    DIRECT_SIQS_ECM_WIDE,
    DIRECT_SIQS_ECM_WIDE_CUBIC,
    LATE_CHILD_REFERENCE_ECM_PREPARED_72_79,
    HandoffRequiredError,
    PretestBudget,
)
from ...execution.worker_contract import digest
from ..workers import WorkerRun

VERSION = "reference-native-direct-siqs-ecm-v1"
PREFIX_VERSIONS = {
    LATE_CHILD_REFERENCE_ECM_PREPARED_72_79: VERSION,
    DIRECT_SIQS_ECM_WIDE: "reference-native-direct-siqs-600k-v1",
    DIRECT_SIQS_ECM_CUBIC: "reference-native-direct-siqs-before-cubic-v1",
    DIRECT_SIQS_ECM_WIDE_CUBIC: (
        "reference-native-direct-siqs-600k-before-cubic-v1"
    ),
    DIRECT_SIQS_ECM_CUBIC_RNS33: (
        "reference-native-direct-siqs-before-rns33-v1"
    ),
    DIRECT_SIQS_ECM_CUBIC_RNS33_32_CURVES: (
        "reference-native-direct-siqs-before-rns33-32-curves-v1"
    ),
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN: (
        "reference-native-direct-siqs-before-rns33-hessian-v1"
    ),
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24: (
        "reference-native-direct-siqs-before-rns33-hessian-24-v1"
    ),
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA: (
        "reference-native-direct-siqs-before-rns33-hessian-24-suyama-24-v1"
    ),
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA_SIQS70: (
        "reference-native-direct-siqs-before-rns33-hessian-24-suyama-24-70-v1"
    ),
}
CUBIC_VERSIONS = {
    DIRECT_SIQS_ECM_CUBIC: "reference-native-direct-siqs-cubic-v1",
    DIRECT_SIQS_ECM_WIDE_CUBIC: "reference-native-direct-siqs-600k-cubic-v1",
    DIRECT_SIQS_ECM_CUBIC_RNS33: "reference-native-direct-siqs-rns33-v1",
    DIRECT_SIQS_ECM_CUBIC_RNS33_32_CURVES: (
        "reference-native-direct-siqs-rns33-32-curves-v1"
    ),
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN: (
        "reference-native-direct-siqs-rns33-hessian-v1"
    ),
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24: (
        "reference-native-direct-siqs-rns33-hessian-24-v1"
    ),
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA: (
        "reference-native-direct-siqs-rns33-hessian-24-suyama-24-v1"
    ),
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA_SIQS70: (
        "reference-native-direct-siqs-rns33-hessian-24-suyama-24-70-v1"
    ),
}
HESSIAN_QUOTAS = {
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN: 16,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24: 24,
    **dict.fromkeys(DIRECT_SIQS_ECM_SUYAMA_SUFFIX_MODES, 24),
}
WIDE_MODES = (DIRECT_SIQS_ECM_WIDE, DIRECT_SIQS_ECM_WIDE_CUBIC)
WIDE_TIER = (10_000, 554_000, 600_000)
WORKERS = 8
STAGE_ONE = "prac-arm64"


def matches(n, original, multiplicity, config):
    """Recognize the measured children using only portfolio state."""
    return (
        multiplicity == 1
        and config.backend == "python-int"
        and 10**79 <= abs(original) < 10**80
        and 10**77 <= n < 10**79
        and n & 1
    )


def is_checkpoint(checkpoint, mode):
    if not isinstance(checkpoint, dict):
        return False
    version = checkpoint.get("version")
    return version == PREFIX_VERSIONS[mode] or (
        mode in CUBIC_VERSIONS and version == CUBIC_VERSIONS[mode]
    )


def run(n, *, config, budget, seed, lineage, checkpoint):
    """Keep the original assignments and protect the relation allowance."""
    from .executor import ReferenceECMExecutor
    from .late_child import TIERS

    mode = config.allocation.mode
    version = PREFIX_VERSIONS[mode]
    widened = mode in WIDE_MODES
    cubic_version = CUBIC_VERSIONS.get(mode)

    class DirectSIQSExecutor(ReferenceECMExecutor):
        @property
        def _version(self):
            return version

    # The curve quotas bound this separate search. Both phases use one
    # root ledger and keep the caller's fallback time and CPU reserves.
    policy = replace(
        config.allocation,
        mode="campaign",
        pretest_work=None,
        pretest_seconds=None,
        pretest_cpu_seconds=None,
    )
    budget = PretestBudget(budget, policy, fallback=True)
    if (
        cubic_version is not None
        and isinstance(checkpoint, dict)
        and checkpoint.get("version") == cubic_version
    ):
        return _run_tail(
            n,
            mode,
            budget,
            seed,
            lineage,
            requested=config.ecm_kernel,
            checkpoint=checkpoint,
        )

    executor = DirectSIQSExecutor(
        seed=seed,
        workers=WORKERS,
        stage_one=STAGE_ONE,
        paired_tiers=((10_000, 554_000, 630),),
        paired_stage_two_bounds=(WIDE_TIER,) if widened else (),
        reuse_checked_image=True,
    )
    outcome = executor.run(
        n,
        config=replace(config, ecm_kernel="python", ecm_tiers=TIERS),
        budget=budget,
        lineage=lineage,
        checkpoint=checkpoint,
    )
    execution = outcome.stats["ecm_execution"]
    execution.update(
        requested=config.ecm_kernel,
        reason=mode,
        mathematical_stream="manifest",
        boundary="direct-siqs",
    )
    if (
        cubic_version is not None
        and outcome.reason == "curves_exhausted"
        and outcome.resource_stop is None
    ):
        return _run_tail(
            n,
            mode,
            budget,
            seed,
            lineage,
            requested=config.ecm_kernel,
            execution=execution,
        )
    return outcome


def _run_tail(
    n,
    mode,
    budget,
    seed,
    lineage,
    *,
    requested,
    execution=None,
    checkpoint=None,
):
    from .late_child import TIERS
    from .late_child_tail import (
        FOLLOWUP_STREAM,
        GEOMETRY,
        STREAM,
        SUYAMA_32K_BOUNDS,
        followup_sigmas,
        hessian_suffix_sigmas,
        run_extension,
        tail_sigmas,
    )
    from .owner import CURSOR_32K_CODEC, DIRECT_SHORT_33_CODEC

    version = CUBIC_VERSIONS[mode]
    sigmas = tail_sigmas(n, seed, lineage)
    hessian_quota = HESSIAN_QUOTAS.get(mode)
    extended = (
        mode == DIRECT_SIQS_ECM_CUBIC_RNS33_32_CURVES
        or hessian_quota is not None
    )
    if extended:
        # The direct handoff binds the original parent in its lineage.
        # Submit both waves together so the polynomial owner stays live.
        original = int(lineage.split("/", 1)[0])
        sigmas += followup_sigmas(n, seed, original, sigmas)
    suffix = ()
    if mode in DIRECT_SIQS_ECM_SUYAMA_SUFFIX_MODES:
        suffix = hessian_suffix_sigmas(n, seed, original, sigmas)
    bounds, codec = SUYAMA_32K_BOUNDS, CURSOR_32K_CODEC
    if (
        mode == DIRECT_SIQS_ECM_CUBIC_RNS33 or extended
    ) and n.bit_length() > 256:
        codec = DIRECT_SHORT_33_CODEC
    identity_fields = [
        version,
        n,
        seed,
        lineage,
        bounds,
        GEOMETRY,
        codec,
        STAGE_ONE,
        WORKERS,
        sigmas,
    ]
    if hessian_quota is not None:
        from . import hessian_followup

        identity_fields.append(hessian_followup.CATALOGUE_ID)
    if suffix:
        identity_fields.append(suffix)
    identity = digest(identity_fields)
    search = None
    if checkpoint is None:
        prefix_build = execution["build"]["library_sha256"]
    else:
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
            raise ValueError("invalid direct-SIQS cubic checkpoint")
        prefix_build, search = payload["prefix_build"], payload["search"]
        decisions = [
            dict(
                tier=i,
                b1=b1,
                b2=b2,
                quota=quota,
                completed=quota,
                progress="saved",
            )
            for i, (b1, b2, quota) in enumerate(TIERS)
        ]
        final = decisions[-1]
        final["paired_wheel"] = 630
        if mode in WIDE_MODES:
            final.update(b2=WIDE_TIER[2], assignment_b2=WIDE_TIER[1])
        execution = dict(
            requested=requested,
            backend="reference-native",
            implementation="reference-native",
            topology="threads",
            workers=WORKERS,
            actual_workers=0,
            discarded_actions=0,
            native_entries=0,
            build={"library_sha256": prefix_build},
            reason=mode,
            stage_one=STAGE_ONE,
            mathematical_stream="manifest",
            boundary="direct-siqs",
            tier_decisions=decisions,
        )

    before = budget.used
    stats, saved = {"ecm_execution": execution}, None
    try:
        if hessian_quota is not None:
            factor, reason, search, extension, handoff = (
                hessian_followup.run_extension(
                    n,
                    sigmas,
                    budget,
                    original=original,
                    seed=seed,
                    quota=hessian_quota,
                    suffix=suffix,
                    bounds=bounds,
                    codec=codec,
                    stage_one=STAGE_ONE,
                    search=search,
                    execution=execution,
                )
            )
            if handoff:
                stats["pretest_handoff"] = True
        else:
            factor, reason, search, extension = run_extension(
                n,
                sigmas,
                budget,
                bounds=bounds,
                codec=codec,
                stage_one=STAGE_ONE,
                search=search,
                execution=execution,
            )
    except HandoffRequiredError as error:
        # A fallback reserve is a one-way handoff, including on tail resume.
        # The owner closes before this return, as it does on a settled miss.
        factor, reason = None, str(error)
        stats["pretest_handoff"] = True
        extension = dict(
            b1=bounds[0],
            b2=bounds[1],
            quota=len(sigmas),
            mathematical_stream=STREAM,
            stage_one=STAGE_ONE,
            polynomial=[*GEOMETRY, codec],
            progress=reason,
            incurred_actions=budget.used - before,
        )
    else:
        if not stats.get("pretest_handoff") and reason not in (
            "factor",
            "curves_exhausted",
        ):
            # An interruption before opening the cubic owner still leaves
            # the paired prefix paid. The native checkpoint owns its stream
            # and build once there is active cubic progress to restore.
            payload = dict(
                identity=identity, prefix_build=prefix_build, search=search
            )
            saved = dict(
                version=version, payload=payload, digest=digest(payload)
            )
    if extended:
        extension["followup_stream"] = FOLLOWUP_STREAM
    execution["extension"] = extension
    return WorkerRun(factor, reason, saved, stats, budget.stop)
