"""Explicit complete native execution of the current v4 package controller."""

from collections import OrderedDict
from threading import Lock
from types import SimpleNamespace

from ..execution.portfolio_config import close_execution_context
from . import curve_optimized_setup as construction
from . import curve_quotients
from .curve_differential import Plans
from .curve_exact_chains import ChainStore
from .curve_families import digest
from .curve_native import source_identity
from .curve_native_checks import NativeCurveChecks
from .curve_native_continuation import (
    NativeContinuation,
    NativePreparedStageOne,
)
from .curve_native_differential import NativeLadderReplay, compile_batch
from .curve_native_kummer import NativeKummerPoints, compile_kummer
from .curve_native_scheduled import NativeScheduledPoints, compile_scheduled
from .curve_native_search_common import (
    NativeSetupArithmetic,
    admit_components,
    cached_program,
    discard_programs,
)
from .curve_optimized_search import OptimizedSearch


class _SetupArithmetic(NativeSetupArithmetic):
    def _new_stream(self, n, seed, curve, config):
        if config.family == "cd":
            if curve != curve_quotients.CD_STREAM:
                raise ValueError("native Cd parameter identity changed")
            # Cd uses the existing affine32 parameter permutation, with no
            # auxiliary-point arithmetic. Its actual setup belongs to C.
            self.stream = construction.AuxiliaryStream(n, seed, curve, config)
            return self.stream
        return super()._new_stream(n, seed, curve, config)


class NativeOptimizedSearch(OptimizedSearch):
    """Native v4 arithmetic with unchanged finite plans/attempt boundaries."""

    version = "f2-native-optimized-packages-v1"

    def __init__(self, n, seed, config, budget):
        if type(config) is not self.config_type:
            raise TypeError("configuration does not match native v4 search")
        if config.backend != "python-int":
            raise ValueError(
                "native owner requires the python-int control recipe"
            )
        super().__init__(n, seed, config, budget)
        self.native_source = source_identity()
        self.identity = digest(
            [self.identity, "native-gmp", self.native_source]
        )
        self.native_checks = NativeCurveChecks()
        self.native_scheduled = NativeScheduledPoints()
        self.native_kummer = NativeKummerPoints()
        self.native_replay = NativeLadderReplay()
        self.native_prepared = NativePreparedStageOne()
        self.native_continuation = NativeContinuation()
        self.setup_api = _SetupArithmetic(self.native_checks)
        self.quotient_api = SimpleNamespace(
            CD_STREAM=curve_quotients.CD_STREAM,
            setup_cd=self.native_kummer.setup_cd,
            quotient_package=self.native_kummer.quotient_package,
            multiply=self._kummer_multiply,
        )
        self.point_kernels = SimpleNamespace(multiply=self._edwards_multiply)
        self.replay_store = ChainStore()
        self.replay_plans = Plans(self.replay_store)
        self._compiled = OrderedDict()
        self._compiled_bytes = 0
        self._history_ready = False
        self._native_admitted = False
        self._run_lock = Lock()
        self.closed = False

    def _prepare(self):
        if not self._native_admitted and self.n % 2:
            admit_components(
                self.native_checks,
                self.n,
                self.budget,
                (
                    (
                        "curve_family_auxiliary_abi",
                        "ecm_curve_family_auxiliary_abi",
                        1,
                    ),
                    (
                        "curve_family_construction_abi",
                        "ecm_curve_family_construction_abi",
                        1,
                    ),
                    (
                        "curve_family_schedule_abi",
                        "ecm_curve_family_scheduled_abi",
                        1,
                    ),
                    (
                        "curve_family_kummer_abi",
                        "ecm_curve_family_kummer_abi",
                        1,
                    ),
                    (
                        "curve_family_differential_abi",
                        "ecm_curve_family_differential_abi",
                        1,
                    ),
                    (
                        "curve_family_ladder_replay_abi",
                        "ecm_curve_family_ladder_replay_abi",
                        1,
                    ),
                    (
                        "curve_family_prepared_abi",
                        "ecm_curve_family_prepared_abi",
                        1,
                    ),
                    (
                        "curve_family_continuation_abi",
                        "ecm_curve_family_continuation_abi",
                        1,
                    ),
                ),
            )
            self._native_admitted = True
        super()._prepare()
        if not self._history_ready:
            for a24, points in self.seen.items():
                for point in points:
                    self.native_checks.duplicate(
                        self.n, a24, point, self.budget
                    )
            self._history_ready = True

    def _compiled_program(self, key, build):
        return cached_program(
            self, key, build, retain=self.config.reuse_chunk_plans
        )

    def _edwards_multiply(
        self, point, plan, d, n, config, budget, *, final=False
    ):
        def build():
            budget.consume(512 + len(plan.operations))
            program = compile_scheduled(plan)
            return program, 1024 + len(program.operations) + (
                program.scalar.bit_length() + 7
            ) // 8

        program = self._compiled_program(("scheduled", plan), build)
        try:
            return self.native_scheduled.multiply(
                program, point, d, n, config, budget, final=final
            )
        finally:
            if not config.reuse_chunk_plans:
                discard_programs(self.native_scheduled)

    def _kummer_multiply(self, point, plan, coefficient, n, config, budget):
        def build():
            budget.consume(512 + len(plan.operations))
            program = compile_kummer(plan)
            return program, 1024 + len(program.operations) + (
                program.scalar.bit_length() + 7
            ) // 8

        program = self._compiled_program(("kummer", plan), build)
        try:
            return self.native_kummer.multiply(
                program, point, coefficient, n, config, budget
            )
        finally:
            if not config.reuse_chunk_plans:
                discard_programs(self.native_kummer)

    def _recovery_program(self, powers):
        def build():
            program = compile_batch(
                powers,
                self.replay_plans,
                self.budget,
                retain=self.config.reuse_chunk_plans,
            )
            size = 1024 + sum(
                len(unit.fast.code)
                + len(unit.unit.code)
                + len(unit.fast_masks)
                + len(unit.unit_masks)
                + 128
                for unit in program.units
            )
            return program, size

        return self._compiled_program(("recovery", tuple(powers)), build)

    def _recover(self, job, reason):
        job["edwards_fallbacks"] += 1
        job["edwards_fallback_reason"] = reason
        job.pop("edwards_point", None)
        value = tuple(job["value"])
        for start in range(0, len(job["powers"]), 16):
            program = self._recovery_program(job["powers"][start : start + 16])
            try:
                value, factor = self.native_replay.replay(
                    program, value, self.n, job["a24"], self.budget
                )
            finally:
                if not self.config.reuse_chunk_plans:
                    discard_programs(self.native_replay)
            if value is None:
                job.update(done=True, phase="replay", factor=factor)
                return
        job.update(value=list(value), powers=[])

    def _duplicate(self, job):
        return self.native_checks.duplicate(
            self.n,
            job["a24"],
            tuple(job["value"]),
            self.budget,
            seen=self.seen,
        )

    def _handoff(self, job, search_identity):
        return self.native_checks.handoff(
            self.n,
            job["a24"],
            tuple(job["value"]),
            search_identity,
            self.budget,
            trusted=self.config.trusted_points
            and bool(job.get("v4_curve_verified")),
        )

    def _advance(self, job):
        if job["phase"] == "stage_one":
            if "edwards_point" in job:
                return super()._advance(job)
            return self.native_prepared.run(
                job,
                self.budget,
                self.context,
                self.production,
                family=self.config.family,
            )
        if job["phase"] != "stage_two_setup":
            raise ValueError("native v4 search lost its continuation boundary")
        result = self.native_continuation.run(
            self.n,
            tuple(job["value"]),
            job["a24"],
            job["b1"],
            job["b2"],
            self.budget,
            self.context,
            self.production,
            family=self.config.family,
        )
        for key, value in result.items():
            if key not in ("n", "seed", "b1", "b2", "curve_family_source"):
                job[key] = value

    def _owners(self):
        return (
            self.native_checks,
            self.native_scheduled,
            self.native_kummer,
            self.native_replay,
            self.native_prepared,
            self.native_continuation,
            self.stream,
        )

    @property
    def native_entries(self):
        return sum(
            getattr(owner, "native_entries", 0) for owner in self._owners()
        )

    def _attempt(self, index):
        before = self.native_entries
        self.native_prepared.last_phase = (
            self.native_continuation.last_phase
        ) = None
        record = super()._attempt(index)
        phase = (
            self.native_continuation.last_phase
            or self.native_prepared.last_phase
        )
        if phase is not None:
            record["phase"] = phase
        record.update(
            execution_backend="native-gmp",
            native_entries=self.native_entries - before,
        )
        return record

    def result(self):
        result = super().result()
        result.update(
            arithmetic_backend="native-gmp",
            native_source=self.native_source,
            native_entries=self.native_entries,
        )
        return result

    def run(self, *, max_attempts=None):
        if not self._run_lock.acquire(blocking=False):
            raise RuntimeError("native v4 search is active")
        try:
            if self.closed:
                raise RuntimeError("native v4 search is closed")
            return super().run(max_attempts=max_attempts)
        finally:
            self._run_lock.release()

    def checkpoint(self):
        if not self._run_lock.acquire(blocking=False):
            raise RuntimeError("cannot checkpoint active native v4 search")
        try:
            return super().checkpoint()
        finally:
            self._run_lock.release()

    def close(self):
        if not self._run_lock.acquire(blocking=False):
            raise RuntimeError("cannot close active native v4 search")
        try:
            if self.closed:
                return
            try:
                for owner in self._owners():
                    close = getattr(owner, "close", None)
                    if close is not None:
                        close()
            finally:
                close_execution_context(self.context)
                self._compiled.clear()
                self._compiled_bytes = 0
                self.closed = True
        finally:
            self._run_lock.release()

    def __enter__(self):
        if self.closed:
            raise RuntimeError("native v4 search is closed")
        return self

    def __exit__(self, *exception):
        self.close()

    def __getstate__(self):
        raise TypeError(
            "checkpoint canonical attempt state, never native pointers"
        )
