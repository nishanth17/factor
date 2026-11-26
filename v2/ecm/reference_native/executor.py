"""Explicit portfolio adapter for the native reference ECM search."""

import threading

from ...execution.budget import BudgetExhaustedError
from ...execution.worker_contract import Manifest, digest, integer
from ..workers import WorkerRun, arithmetic_options
from .owner import MAX_B2, MAX_WORKERS, NativeECM

VERSION = "reference-native-portfolio-v2"
BACKEND = "reference-native"


class ReferenceECMExecutor:
    """Use the portfolio's assignment stream and release ECM before handoff."""

    def __init__(self, *, seed=0, workers=1):
        self.seed = integer(seed, "method seed", 0, 2**256 - 1)
        self.workers = integer(workers, "workers", 1, MAX_WORKERS)
        self.identity = digest([VERSION, self.seed, self.workers])
        self.lock = threading.Lock()

    def run(self, n, *, config, budget, lineage="root", checkpoint=None):
        if (
            config.backend != "python-int"
            or config.ecm_kernel != "python"
            or config.ecm_pair_distance is not None
            or config.ecm_pair_wheel is not None
        ):
            raise ValueError("incompatible native reference ECM configuration")
        if not n & 1 or n.bit_length() > 1024:
            raise ValueError(
                "reference ECM requires an odd 3..1024-bit modulus"
            )
        if any(b2 > MAX_B2 for _, b2, quota in config.ecm_tiers if quota):
            raise ValueError("reference ECM B2 exceeds the supported range")
        if self.identity != digest([VERSION, self.seed, self.workers]):
            raise ValueError("reference ECM executor configuration changed")
        if not self.lock.acquire(blocking=False):
            raise RuntimeError("reference ECM executor is active")
        try:
            manifest = Manifest(
                n, self.seed, lineage, arithmetic_options(config, None)
            )
            return self._run(manifest, budget, checkpoint)
        finally:
            self.lock.release()

    def _resume(self, manifest, checkpoint):
        if checkpoint is None:
            return 0, None, None

        payload = (
            checkpoint.get("payload") if isinstance(checkpoint, dict) else None
        )
        if (
            not isinstance(payload, dict)
            or checkpoint.get("version") != VERSION
            or checkpoint.get("digest") != digest(payload)
            or payload.get("manifest") != manifest.identity
        ):
            raise ValueError("reference ECM portfolio checkpoint changed")
        tier = integer(payload.get("tier"), "tier", 0, len(manifest.tiers) - 1)
        search, build = payload.get("search"), payload.get("build")
        if (
            search is not None
            and (not isinstance(search, dict) or not manifest.tiers[tier][2])
        ) or (build is not None and not isinstance(build, str)):
            raise ValueError("invalid reference ECM portfolio progress")
        return tier, search, build

    def _run(self, manifest, budget, checkpoint):
        start_tier, search, build = self._resume(manifest, checkpoint)
        decisions = []
        native_entries, peak_workers, discarded_actions = 0, 0, 0
        offset = 0
        factor, reason, saved = None, "curves_exhausted", {}
        for tier, (b1, b2, quota) in enumerate(manifest.tiers):
            decision = dict(tier=tier, b1=b1, b2=b2, quota=quota)
            decisions.append(decision)
            first, offset = offset, offset + quota
            if tier < start_tier:
                decision.update(completed=quota, progress="saved")
                continue
            if reason != "curves_exhausted" or not quota:
                decision.update(completed=0, progress="not-reached")
                continue

            try:
                budget.consume(0)
                with NativeECM(b1, b2, budget, workers=self.workers) as owner:
                    if build is not None and owner.build != build:
                        raise ValueError(
                            "reference ECM portfolio build changed"
                        )
                    build = owner.build
                    result = owner.run(
                        manifest.n,
                        (
                            manifest.assignment(i)["sigma"]
                            for i in range(first, offset)
                        ),
                        budget,
                        checkpoint=search,
                    )
                    native_entries += owner.entries
                    peak_workers = max(peak_workers, owner.peak_workers)
                    discarded_actions += owner.discarded_actions
            except BudgetExhaustedError as error:
                reason = str(error)
                saved = self._save(manifest, tier, search, build)
                decision.update(completed=0, progress="stopped-before-search")
            else:
                factor, reason = result.factor, result.reason
                decision.update(
                    completed=result.completed,
                    saturated=result.saturated,
                    progress=reason,
                )
                if result.checkpoint is not None:
                    saved = self._save(
                        manifest, tier, result.checkpoint, build
                    )
            search = None

        execution = dict(
            requested=BACKEND,
            backend=BACKEND,
            implementation="reference-native",
            topology="scalar" if self.workers == 1 else "threads",
            workers=self.workers,
            actual_workers=peak_workers,
            discarded_actions=discarded_actions,
            native_entries=native_entries,
            build=None if build is None else {"library_sha256": build},
            reason="explicit_executor",
            tier_decisions=decisions,
        )
        return WorkerRun(
            divisor=factor,
            reason=reason,
            checkpoint=saved,
            stats={"ecm_execution": execution},
            resource_stop=budget.stop,
        )

    @staticmethod
    def _save(manifest, tier, search, build):
        payload = dict(
            manifest=manifest.identity, tier=tier, search=search, build=build
        )
        return dict(version=VERSION, payload=payload, digest=digest(payload))
