"""Opt-in cubic ECM after the ordinary late-child prefix exhausts."""

from random import Random

from ...execution.allocation import LATE_CHILD_REFERENCE_ECM_TAIL
from ...execution.budget import BudgetExhaustedError
from ...execution.worker_contract import digest
from ..workers import WorkerRun
from . import late_child
from .owner import NativeECM

VERSION = "reference-native-late-child-tail-v1"
STREAM = "middle-child-additional-suyama-v1"
BOUNDS = (40_000, 3_000_000)
GEOMETRY = (4620, 480)
CODEC = "rns-late-short-montgomery-crt"
CURVES, WORKERS = 16, 8


def tail_sigmas(n, seed, lineage):
    """Reuse the independent assignment stream from the measured tail."""
    generator = Random(int(digest([STREAM, n, seed, lineage]), 16))
    return tuple(generator.randrange(6, 2**63) for _ in range(CURVES))


def run(n, *, config, budget, seed, lineage, checkpoint):
    """Pay the fixed tail only after the existing prefix fully settles."""
    tail_resume = (
        isinstance(checkpoint, dict) and checkpoint.get("version") == VERSION
    )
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
        execution["reason"] = LATE_CHILD_REFERENCE_ECM_TAIL
        if prefix.reason != "curves_exhausted" or prefix.resource_stop:
            return prefix
        prefix_build = execution["build"]["library_sha256"]

    # Padding restores headroom for four-word point moduli near the radix.
    stage_one = "prac-arm64-padded" if n.bit_length() > 252 else "prac-arm64"
    sigmas = tail_sigmas(n, seed, lineage)
    identity = digest(
        [
            VERSION,
            n,
            seed,
            lineage,
            BOUNDS,
            GEOMETRY,
            CODEC,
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
        # Only new calls belong in the execution counters after resume.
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
            reason=LATE_CHILD_REFERENCE_ECM_TAIL,
            stage_one="prac-arm64",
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

    before = budget.used
    extension = dict(
        b1=BOUNDS[0],
        b2=BOUNDS[1],
        quota=CURVES,
        stage_one=stage_one,
        polynomial=[*GEOMETRY, CODEC],
        mathematical_stream=STREAM,
    )
    factor = None
    try:
        with NativeECM(
            *BOUNDS,
            budget,
            workers=WORKERS,
            stage_one=stage_one,
            polynomial=GEOMETRY,
            polynomial_codec=CODEC,
            polynomial_extension="dickson-3",
        ) as owner:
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
            extension.update(
                completed=result.completed,
                saturated=result.saturated,
                progress=reason,
                factor_stage=result.factor_stage,
                build={"library_sha256": owner.build},
                polynomial_work=owner.polynomial_work,
                discarded_polynomial_work=owner.discarded_polynomial_work,
            )
    except BudgetExhaustedError as error:
        reason = str(error)
        extension["progress"] = "stopped-before-search"

    # The prefix is already paid even if opening the tail reached the root
    # limit. Save that boundary with an empty or native-owned search state.
    saved = None
    if reason not in ("factor", "curves_exhausted"):
        payload = dict(
            identity=identity, prefix_build=prefix_build, search=search
        )
        saved = dict(version=VERSION, payload=payload, digest=digest(payload))
    extension["incurred_actions"] = budget.used - before
    execution["extension"] = extension
    return WorkerRun(
        factor, reason, saved, {"ecm_execution": execution}, budget.stop
    )
