"""Explicit native execution of the current exact-chain family search."""

from collections import OrderedDict
from threading import Lock
from types import SimpleNamespace

from ..execution.portfolio_config import close_execution_context
from . import prac
from .curve_chain_search import ChainSearch
from .curve_families import digest
from .curve_native import source_identity
from .curve_native_checks import NativeCurveChecks
from .curve_native_continuation import NativeContinuation
from .curve_native_differential import NativeDifferentialBatch, compile_batch
from .curve_native_models import NativeModels
from .curve_native_pairs import NativePairedContinuation
from .curve_native_programs import compile_full
from .curve_native_recovery import NativeHessianRecovery
from .curve_native_search_common import (
    NativeSetupArithmetic,
    admit_components,
    cached_program,
    discard_programs,
)


class NativeChainSearch(ChainSearch):
    """Exact family attempts with native numerical work and durable boundaries.

    ChainConfig defines the same numerical experiment as its Python control.
    This explicit owner selects native execution; its separate identity binds
    the actual backend/source. Canonical images also retain paired/wheel
    continuation; the distinct Hessian cubic keeps its explicit refusal.
    """

    version = "f2-native-exact-chain-search-v1"

    def __init__(self, n, seed, config, budget):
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
        self.native_models = NativeModels()
        self.native_recovery = NativeHessianRecovery()
        self.native_differential = NativeDifferentialBatch()
        self.native_continuation = (
            NativePairedContinuation()
            if config.pair_distance is not None
            or config.pair_wheel is not None
            else NativeContinuation()
        )
        self.setup_api = NativeSetupArithmetic(self.native_checks)
        self.catalogue_api = SimpleNamespace(
            setup=self.native_models.setup,
            montgomery=self.native_models.montgomery,
            hessian_replay=self.native_recovery.replay,
        )
        self.cubic_api = SimpleNamespace(
            image=self.native_models.cubic_image,
            CubicContext=lambda context, alpha, beta, budget: SimpleNamespace(
                alpha=alpha, beta=beta
            ),
        )
        self.full_kernels = SimpleNamespace(multiply=self._full_multiply)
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
                        "curve_family_models_abi",
                        "ecm_curve_family_models_abi",
                        1,
                    ),
                    (
                        "curve_family_recovery_abi",
                        "ecm_curve_family_recovery_abi",
                        1,
                    ),
                    (
                        "curve_family_differential_abi",
                        "ecm_curve_family_differential_abi",
                        1,
                    ),
                    (
                        "curve_family_continuation_abi",
                        "ecm_curve_family_continuation_abi",
                        1,
                    ),
                    (
                        "curve_family_sequence_abi",
                        "ecm_curve_family_sequence_abi",
                        1,
                    ),
                )
                + (
                    (
                        (
                            "curve_family_pairs_abi",
                            "ecm_curve_family_pairs_abi",
                            1,
                        ),
                    )
                    if isinstance(
                        self.native_continuation, NativePairedContinuation
                    )
                    else ()
                ),
            )
            self._native_admitted = True
        super()._prepare()
        if not self._history_ready:
            # Rehydration is idempotent if a stop occurs after C commits an
            # insertion. Original validation already checked this canonical
            # saved history; no new point or search identity is generated.
            for a24, points in self.seen.items():
                for point in points:
                    self.native_checks.duplicate(
                        self.n, a24, point, self.budget
                    )
            self._history_ready = True

    def _duplicate(self, job):
        if job["model"] == "hessian":
            return False
        return self.native_checks.duplicate(
            self.n,
            job["a24"],
            tuple(job["value"]),
            self.budget,
            seen=self.seen,
        )

    def _compiled_program(self, key, build):
        return cached_program(
            self, key, build, retain=self.config.reuse_chains
        )

    @staticmethod
    def _discard_programs(owner):
        # The native operation has returned and released its borrower. Reuse
        # off must also rebuild native registrations on the next execution.
        discard_programs(owner)

    def _full_program(self, chain, model, coordinate_scheduling, fast, budget):
        def build():
            budget.consume(512 + 8 * len(chain.actions))
            program = compile_full(
                chain,
                model=model,
                coordinate_scheduling=coordinate_scheduling,
                native_tripling=fast,
            )
            return program, 1024 + len(program.code) + 8 * len(
                program.normalize_slots
            )

        return self._compiled_program(
            ("full", chain, model, coordinate_scheduling, fast), build
        )

    def _full_multiply(
        self,
        point,
        chain,
        a,
        d,
        n,
        budget,
        *,
        model="edwards",
        pooled=True,
        fast=True,
        affine_base=False,
        backend="python-int",
        inverse_d=None,
        cached_addends=True,
        normalized_table=False,
        coefficient_free=False,
        coordinate_scheduling=True,
        final=False,
    ):
        program = self._full_program(
            chain, model, coordinate_scheduling, fast, budget
        )
        try:
            return self.native_models.multiply(
                program,
                point,
                a,
                d,
                n,
                budget,
                pooled=pooled,
                affine_base=affine_base,
                cached_addends=cached_addends,
                normalized_table=normalized_table,
                coefficient_free=coefficient_free,
                final=final,
            )
        finally:
            if not self.config.reuse_chains:
                self._discard_programs(self.native_models)

    def _differential_program(self, powers, family):
        def build():
            result = compile_batch(
                powers,
                self.differential_plans,
                self.budget,
                family=family,
                retain=self.config.reuse_chains,
            )
            size = 1024 + sum(
                len(unit.fast.code)
                + len(unit.unit.code)
                + len(unit.fast_masks)
                + len(unit.unit_masks)
                + 128
                for unit in result.units
            )
            return result, size

        return self._compiled_program(
            ("differential", tuple(powers), family), build
        )

    def _batch(self, powers, point, coefficient, *, pooled, family):
        program = self._differential_program(powers, family)
        cubic = self.cubic_context
        try:
            return self.native_differential.batch(
                program,
                point,
                self.n,
                cubic.alpha if cubic else coefficient,
                self.budget,
                beta=cubic.beta if cubic else 1,
                model="cubic" if cubic else "montgomery",
                pooled=pooled,
            )
        finally:
            if not self.config.reuse_chains:
                self._discard_programs(self.native_differential)

    def _montgomery(self, scalar, point, a24):
        result, factor, _ = self._batch(
            ((scalar, scalar),), point, a24, pooled=False, family="prac"
        )
        if result is None:
            raise prac.NonunitPointError(factor)
        return result

    def _differential_batch(self, job, powers):
        point, factor, replayed = self._batch(
            powers,
            tuple(job["value"]),
            job["a24"],
            pooled=self.config.pooled_gcd,
            family=self.config.differential_family,
        )
        job["chain_chunks"] = job.get("chain_chunks", 0) + 1
        job["chain_replays"] = job.get("chain_replays", 0) + int(replayed)
        if point is None:
            job.update(done=True, phase="replay", factor=factor)
        else:
            job["value"] = list(point)

    def _check_montgomery(self, job):
        mapped, factor = self.native_checks.chart(
            tuple(job["value"]), self.n, self.budget
        )
        if factor or mapped is None:
            job.update(done=True, phase="replay", factor=factor)

    def _map_full_output(self, point):
        return self.native_checks.chart(
            point, self.n, self.budget, edwards=True
        )

    def _handoff(self, job, search_identity):
        if job["model"] == "hessian":
            return super()._handoff(job, search_identity)
        return self._convert(
            self.native_checks.handoff,
            self.n,
            job["a24"],
            tuple(job["value"]),
            search_identity,
            self.budget,
        )

    def _full_sequence(self, job):
        """Advance exact ordered coverage, retaining safe replay boundaries."""
        prefix = job["prefix_index"] < len(self.prefix)
        start = job["prefix_index"] if prefix else job["power_index"]
        source = self.prefix if prefix else self.remaining
        end = min(start + self.config.batch_size, len(source))
        programs, powers = [], []
        for index in range(start, end):
            if prefix:
                chain = self.prefix[index]
                residue, factors = chain.scalar, []
                for prime, _ in self.powers:
                    self.budget.consume(1)
                    part = 1
                    while residue % prime == 0:
                        residue //= prime
                        part *= prime
                    if part > 1:
                        factors.append((prime, part))
                    if residue == 1:
                        break
                if residue != 1:
                    raise ArithmeticError("native prefix lost prime coverage")
            else:
                prime, scalar = self.remaining[index]
                factors = [(prime, scalar)]
                strategy = (
                    self.config.strategy
                    if self.config.strategy
                    in ("binary", "window", "double_base")
                    else "double_base"
                )
                chain = self.chain_store.get(
                    scalar,
                    strategy,
                    self.budget,
                    retain=self.config.reuse_chains,
                    weights=self.weights,
                )
            programs.append(
                self._full_program(
                    chain,
                    job["model"],
                    self.config.coordinate_scheduling,
                    self.config.fast_formulas,
                    self.budget,
                )
            )
            powers.append(factors)

        final = (
            self.config.fused_handoff
            and job["model"] == "edwards"
            and end == len(source)
            and (
                not prefix
                or self.config.strategy == "mixed"
                or not self.remaining
            )
        )
        try:
            result = self.native_models.multiply_batch(
                tuple(programs),
                job["full_point"],
                job["full_a"],
                job["full_d"],
                self.n,
                self.budget,
                mapped=tuple(job["value"])
                if job["model"] == "edwards"
                else None,
                pooled=self.config.pooled_gcd,
                affine_base=self.config.affine_base,
                cached_addends=self.config.cached_addends,
                normalized_table=self.config.normalized_table,
                coefficient_free=self.config.coefficient_free,
                final=final,
            )
        finally:
            if not self.config.reuse_chains:
                self._discard_programs(self.native_models)

        job["prefix_index" if prefix else "power_index"] += result.attempted
        job["edwards_chunks"] += result.attempted
        if result.point is not None:
            job["full_point"] = result.point
        if result.mapped is not None:
            job["value"] = list(result.mapped)
        if result.factor:
            job.update(done=True, factor=result.factor)
        elif result.exceptional:
            self._replay(job, powers[result.completed])
        elif result.point is None:
            job["montgomery_only"] = True

    def _advance(self, job):
        if job["phase"] == "stage_one":
            if not job["montgomery_only"] and (
                job["prefix_index"] < len(self.prefix)
                or (
                    job["power_index"] < len(self.remaining)
                    and self.config.strategy not in ("mixed", "prac")
                )
            ):
                return self._full_sequence(job)
            return super()._advance(job)
        if job["phase"] != "stage_two_setup":
            raise ValueError("native search lost its continuation boundary")
        cubic = self.cubic_context
        options = (
            {}
            if isinstance(self.native_continuation, NativePairedContinuation)
            else dict(
                beta=cubic.beta if cubic else 1,
                model="cubic" if cubic else "montgomery",
            )
        )
        result = self.native_continuation.run(
            self.n,
            tuple(job["value"]),
            cubic.alpha if cubic else job["a24"],
            job["b1"],
            job["b2"],
            self.budget,
            self.context,
            self.production,
            family=self.config.family,
            **options,
        )
        for key, value in result.items():
            if key not in ("n", "seed", "b1", "b2", "curve_family_source"):
                job[key] = value

    @property
    def native_entries(self):
        owners = (
            self.native_models,
            self.native_checks,
            self.native_recovery,
            self.native_differential,
            self.native_continuation,
        )
        return sum(owner.native_entries for owner in owners) + (
            self.stream.native_entries if self.stream else 0
        )

    def _attempt(self, index):
        before = self.native_entries
        self.native_continuation.last_phase = None
        record = super()._attempt(index)
        if self.native_continuation.last_phase is not None:
            record["phase"] = self.native_continuation.last_phase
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
            raise RuntimeError("native search is active")
        try:
            if self.closed:
                raise RuntimeError("native search is closed")
            return super().run(max_attempts=max_attempts)
        finally:
            self._run_lock.release()

    def checkpoint(self):
        if not self._run_lock.acquire(blocking=False):
            raise RuntimeError("cannot checkpoint active native search")
        try:
            return super().checkpoint()
        finally:
            self._run_lock.release()

    def close(self):
        if not self._run_lock.acquire(blocking=False):
            raise RuntimeError("cannot close active native search")
        try:
            if self.closed:
                return
            owners = (
                self.native_models,
                self.native_checks,
                self.native_recovery,
                self.native_differential,
                self.native_continuation,
                self.stream,
            )
            try:
                for owner in owners:
                    if owner is not None:
                        owner.close()
            finally:
                close_execution_context(self.context)
                self._compiled.clear()
                self._compiled_bytes = 0
                self.closed = True
        finally:
            self._run_lock.release()

    def __enter__(self):
        if self.closed:
            raise RuntimeError("native search is closed")
        return self

    def __exit__(self, *exception):
        self.close()

    def __getstate__(self):
        raise TypeError(
            "checkpoint canonical attempt state, never native pointers"
        )
