"""Opt-in exact-chain and JKL experiments; no automatic production routing."""

from dataclasses import dataclass, replace
from time import perf_counter_ns, process_time_ns
from types import SimpleNamespace

from ..common.utils import prime_power
from ..execution.resources import removed_arguments
from ..execution.stage_jobs import (
    new_job,
    peek_prime,
    prime_cursor,
    take_prime,
)
from . import chains as production_chains
from . import core, prac
from . import curve_chain_kernels as kernels
from . import curve_cubic_continuation as cubic
from . import curve_differential as differential
from . import curve_exact_chains as chains
from . import curve_jkl as jkl
from . import curve_optimized_setup as setup
from .curve_families import _NonunitError, digest
from .curve_optimized_kernels import check_chart
from .curve_optimized_search import OptimizedConfig
from .curve_search import CurveSearch, SearchConfig
from .stage_two import StageTwoSchedule, advance_prepared_job


@removed_arguments(("memory_bytes",))
@dataclass(frozen=True)
class ChainConfig(SearchConfig):
    family: str = "suyama11"
    strategy: str = "mixed"
    backend: str = "python-int"
    reuse_chains: bool = True
    pooled_gcd: bool = True
    fast_formulas: bool = True
    affine_base: bool = False
    normalized_table: bool = False
    cached_addends: bool = True
    coefficient_free: bool = False
    trace_conversion: bool = False
    coordinate_scheduling: bool = True
    fused_handoff: bool = True
    differential_family: str = "prac"
    batch_size: int = 16
    pair_distance: int | None = None
    pair_wheel: int | None = None

    def __post_init__(self):
        super().__post_init__()
        if self.arm != "P" or self.family not in (
            "suyama11",
            "gkl4",
            "jkl_edwards",
            "jkl_hessian",
        ):
            raise ValueError("unsupported chain family")
        if self.strategy not in (
            "binary",
            "window",
            "double_base",
            "precomputed",
            "mixed",
            "prac",
        ):
            raise ValueError("unsupported chain strategy")
        if self.backend not in ("python-int", "gmpy2"):
            raise ValueError("unsupported arithmetic backend")
        if (
            self.differential_family not in ("prac", "lucas", "cf")
            or type(self.batch_size) is not int
            or self.batch_size not in (1, 4, 16)
        ):
            raise ValueError("unsupported differential plan")
        for name in (
            "reuse_chains",
            "pooled_gcd",
            "fast_formulas",
            "affine_base",
            "normalized_table",
            "cached_addends",
            "coefficient_free",
            "trace_conversion",
            "coordinate_scheduling",
            "fused_handoff",
        ):
            if type(getattr(self, name)) is not bool:
                raise TypeError("chain flags must be boolean")
        if self.family == "jkl_hessian" and self.coefficient_free:
            raise ValueError(
                "coefficient-free Edwards law is not a Hessian law"
            )
        if self.family == "jkl_hessian" and (
            self.pair_distance is not None or self.pair_wheel is not None
        ):
            raise ValueError("cubic pairing adapter remains uncertified")
        if self.pair_distance is not None or self.pair_wheel is not None:
            self.production_config()

    def production_config(self):
        return replace(
            super().production_config(),
            ecm_pair_distance=self.pair_distance,
            ecm_pair_wheel=self.pair_wheel,
            ecm_program_bytes=1024**2
            if self.pair_distance is not None or self.pair_wheel is not None
            else 0,
        )


class ChainSearch(CurveSearch):
    """Fresh owner caches on resume; scalar coverage survives every switch."""

    version = "f2-exact-chain-packages-v5"
    config_type = ChainConfig
    setup_api = setup
    catalogue_api = jkl
    cubic_api = cubic
    full_kernels = kernels

    def __init__(self, n, seed, config, budget):
        super().__init__(n, seed, config, budget)
        self.chain_store = chains.ChainStore()
        self.differential_weights = (
            (7, 0, 9) if config.family == "jkl_hessian" else (5, 0, 6)
        )
        self.differential_plans = differential.Plans(
            self.chain_store, self.differential_weights
        )
        self.powers = self.prefix = self.remaining = None
        self.stream = None
        self.cubic_context = None
        self.conversion_work = 0
        self.conversion_wall_ns = 0
        self.conversion_cpu_ns = 0
        self.weights = {
            "jkl_hessian": (8, 14, 11),
            "jkl_edwards": (9, 15, 10),
        }.get(config.family, (8, 14, 9))
        self.setup_config = OptimizedConfig(
            family=config.family
            if config.family in ("suyama11", "gkl4")
            else "suyama11"
        )

    def _prepare(self):
        super()._prepare()
        if self.powers is not None:
            return
        if self.config.backend == "gmpy2":
            import gmpy2

            if not callable(gmpy2.mpz):
                raise RuntimeError("GMP integer backend unavailable")
        powers = []
        cursor = prime_cursor(2, self.config.b1 + 1)
        while (
            prime := peek_prime(
                cursor, self.context, self.budget, power_bound=self.config.b1
            )
        ) is not None:
            count = len(cursor["values"]) - cursor["index"]
            self.budget.consume(count * (self.config.b1.bit_length() + 1))
            # Consume the funded prime buffer, retaining maximal powers once
            # for the owner. No curve-specific points enter this schedule.
            read = getattr(self.context, "power_values", None)
            ready = (
                read(
                    cursor["left"],
                    cursor["next"],
                    self.config.b1,
                    cursor["index"],
                    count,
                )
                if read
                else None
            )
            for offset in range(count):
                prime = cursor["values"][cursor["index"]]
                powers.append(
                    (
                        prime,
                        ready[offset]
                        if ready is not None
                        else prime_power(prime, self.config.b1),
                    )
                )
                take_prime(cursor)
        if self.config.strategy in ("precomputed", "mixed"):
            prefix, remaining = chains.smooth_blocks(
                powers, self.budget, self.weights
            )
        else:
            prefix, remaining = (), tuple(powers)
        self.powers, self.prefix, self.remaining = (
            tuple(powers),
            prefix,
            tuple((p, k) for p, k in remaining if k > 1),
        )
        if getattr(self.context, "stage_two_schedule", None) is None:
            self.context.stage_two_schedule = StageTwoSchedule(
                self.context.segment_size, 1024**2
            )
        if self.config.family in ("suyama11", "gkl4"):
            curve = (
                self.setup_api.SUYAMA
                if self.config.family == "suyama11"
                else self.setup_api.GKL
            )
            self.stream = self.setup_api.AuxiliaryStream(
                self.n, self.seed, curve, self.setup_config
            )

    def _setup(self, index):
        job = new_job(
            "ecm",
            self.n,
            int(digest([self.identity, index]), 16),
            self.config.b1,
            self.config.b2,
        )
        try:
            if self.config.family.startswith("jkl_"):
                model = self.config.family[4:]
                rows = jkl.EDWARDS if model == "edwards" else jkl.HESSIAN
                if index >= len(rows):
                    return job, index, "family_exhausted", None
                parameter = (self.seed + index) % len(rows)
                point, a, d = self.catalogue_api.setup(
                    self.n, parameter, model, self.budget
                )
                package = (
                    self._convert(
                        self.catalogue_api.montgomery,
                        point,
                        a,
                        d,
                        self.n,
                        self.budget,
                        parameter,
                    )
                    if model == "edwards"
                    else None
                )
            else:
                model = "edwards"
                parameter = self.stream.parameter(index)
                outcome, d = self.setup_api.setup(
                    self.n, index, self.stream, self.setup_config, self.budget
                )
                if outcome.package is None:
                    return job, parameter, outcome.status, outcome.factor
                package = outcome.package
                point, d = self.setup_api.edwards_point(
                    package, d, self.budget, inverse_first=True
                )
                a = self.n - 1
            job.update(
                phase="stage_one",
                full_point=point,
                model=model,
                full_a=a,
                full_d=d,
                prefix_index=0,
                power_index=0,
                montgomery_only=False,
                edwards_fallbacks=0,
                edwards_chunks=0,
            )
            if model == "hessian":
                job["jkl_row"] = jkl.HESSIAN[parameter]
                job["inverse_d"] = self.setup_api.inverse(
                    d, self.n, self.budget
                )
            if package:
                job.update(value=list(package.point), a24=package.a24)
            return job, parameter, "usable", None
        except _NonunitError as error:
            return (
                job,
                index,
                "factor" if error.divisor < self.n else "retry",
                error.divisor if error.divisor < self.n else None,
            )

    def _duplicate(self, job):
        if job["model"] == "hessian":
            # The finite catalogue is traversed without replacement. Its sole
            # current entry cannot repeat; no fake Montgomery identity is used.
            return False
        return super()._duplicate(job)

    def _convert(self, operation, *args):
        work = self.budget.used
        wall = perf_counter_ns() if self.config.trace_conversion else 0
        cpu = process_time_ns() if self.config.trace_conversion else 0
        try:
            return operation(*args)
        finally:
            self.conversion_work += self.budget.used - work
            if self.config.trace_conversion:
                self.conversion_wall_ns += perf_counter_ns() - wall
                self.conversion_cpu_ns += process_time_ns() - cpu

    def _cubic_switch(self, job):
        mapped = self._convert(
            self.cubic_api.image,
            job["full_point"],
            job["jkl_row"],
            self.n,
            self.budget,
        )
        self.cubic_context = self.cubic_api.CubicContext(
            self.context, mapped.alpha, mapped.beta, self.budget
        )
        job.update(
            value=list(mapped.point),
            a24=0,
            cubic_only=True,
            montgomery_only=True,
        )

    def _handoff(self, job, search_identity):
        if job["model"] != "hessian":
            return self._convert(super()._handoff, job, search_identity)
        try:
            if not job.get("cubic_only"):
                self._cubic_switch(job)
            return SimpleNamespace(
                status="ready", point=tuple(job["value"]), factor=None
            )
        except _NonunitError as error:
            return SimpleNamespace(
                status="factor" if error.divisor < self.n else "saturated",
                point=None,
                factor=error.divisor if error.divisor < self.n else None,
            )

    def _montgomery(self, scalar, point, a24):
        chain = self.chain_store.get(
            scalar,
            "prac",
            self.budget,
            retain=self.config.reuse_chains,
            weights=self.differential_weights,
        )

        def add(*args):
            self.budget.consume(16)
            return (
                self.cubic_context.point_add
                if self.cubic_context
                else core.point_add
            )(*args)

        def double(*args):
            self.budget.consume(16)
            return (
                self.cubic_context.point_double
                if self.cubic_context
                else core.point_double
            )(*args)

        self.budget.consume(len(chain.instructions) + 1)
        if self.config.backend == "gmpy2":
            import gmpy2

            point = tuple(map(gmpy2.mpz, point))
            n, a24 = gmpy2.mpz(self.n), gmpy2.mpz(a24)
        else:
            n = self.n
        return tuple(
            map(
                int,
                prac.multiply(scalar, point, n, a24, add, double, chain=chain),
            )
        )

    def _replay(self, job, powers):
        """Charge discarded work; replay each prime valuation separately."""
        job["edwards_fallbacks"] += 1
        try:
            for prime, power in powers:
                while power > 1:
                    self.budget.consume(32)
                    if job["model"] == "hessian" and not job.get("cubic_only"):
                        job["full_point"] = self.catalogue_api.hessian_replay(
                            job["full_point"], prime, self.n, self.budget
                        )
                    else:
                        job["value"] = list(
                            self._montgomery(
                                prime, tuple(job["value"]), job["a24"]
                            )
                        )
                        job["montgomery_only"] = True
                    power //= prime
            if job["model"] == "edwards" or job.get("cubic_only"):
                self._check_montgomery(job)
        except _NonunitError as error:
            job.update(
                done=True,
                phase="replay",
                factor=error.divisor if error.divisor < self.n else None,
            )
        except prac.NonunitPointError as error:
            job.update(done=True, phase="replay", factor=error.factor)

    def _check_montgomery(self, job):
        mapped, factor = check_chart(tuple(job["value"]), self.n, self.budget)
        if factor or mapped is None:
            job.update(done=True, phase="replay", factor=factor)

    def _differential_batch(self, job, powers):
        arithmetic = self.cubic_context or (
            production_chains if self.config.backend == "python-int" else core
        )
        point, n, coefficient = tuple(job["value"]), self.n, job["a24"]
        if self.config.backend == "gmpy2":
            import gmpy2

            point = tuple(map(gmpy2.mpz, point))
            n, coefficient = gmpy2.mpz(n), gmpy2.mpz(coefficient)
        point, factor, replayed = differential.batch(
            powers,
            point,
            n,
            coefficient,
            self.budget,
            self.differential_plans,
            arithmetic.point_add,
            arithmetic.point_double,
            family=self.config.differential_family,
            retain=self.config.reuse_chains,
            pooled=self.config.pooled_gcd,
        )
        job["chain_chunks"] = job.get("chain_chunks", 0) + 1
        job["chain_replays"] = job.get("chain_replays", 0) + int(replayed)
        if point is None:
            job.update(
                done=True,
                phase="replay",
                factor=int(factor) if factor else None,
            )
        else:
            job["value"] = list(map(int, point))

    def _advance(self, job):
        if job["phase"] != "stage_one":
            if job.get("cubic_only"):
                return cubic.advance(
                    job, self.cubic_context, self.budget, self.production
                )
            return advance_prepared_job(
                job, self.budget, self.context, self.production
            )
        prefix_index = job["prefix_index"]
        if prefix_index < len(self.prefix):
            chain = self.prefix[prefix_index]
            scalar, residue, powers = chain.scalar, chain.scalar, []
            for prime, _ in self.powers:
                self.budget.consume(1)
                part = 1
                while residue % prime == 0:
                    residue //= prime
                    part *= prime
                if part > 1:
                    powers.append((prime, part))
                if residue == 1:
                    break
            job["prefix_index"] += 1
        else:
            index = job["power_index"]
            if index == len(self.remaining):
                job.update(
                    phase="stage_two_setup",
                    cursor=prime_cursor(
                        self.config.b1 + 1, self.config.b2 + 1
                    ),
                )
                return
            prime, scalar = self.remaining[index]
            job["power_index"] += 1
            if scalar == 1:
                return
            powers = [(prime, scalar)]
            if self.config.strategy in ("mixed", "prac"):
                if job["model"] == "hessian" and not job.get("cubic_only"):
                    try:
                        self._cubic_switch(job)
                    except _NonunitError as error:
                        job.update(
                            done=True,
                            phase="replay",
                            factor=error.divisor
                            if error.divisor < self.n
                            else None,
                        )
                        return
                job["montgomery_only"] = True
            chain = None
        if job["montgomery_only"]:
            if prefix_index >= len(self.prefix):
                while len(powers) < self.config.batch_size and job[
                    "power_index"
                ] < len(self.remaining):
                    self.budget.consume(1)
                    prime, power = self.remaining[job["power_index"]]
                    job["power_index"] += 1
                    if power > 1:
                        powers.append((prime, power))
            # A precomputed prefix can contain more than sixteen distinct
            # primes after a recovery switch. Preserve all valuations.
            for start in range(0, len(powers), self.config.batch_size):
                self._differential_batch(
                    job, powers[start : start + self.config.batch_size]
                )
                if job["done"]:
                    break
            return
        if chain is None:
            strategy = (
                self.config.strategy
                if self.config.strategy in ("binary", "window", "double_base")
                else "double_base"
            )
            chain = self.chain_store.get(
                scalar,
                strategy,
                self.budget,
                retain=self.config.reuse_chains,
                weights=self.weights,
            )
        result = self.full_kernels.multiply(
            job["full_point"],
            chain,
            job["full_a"],
            job["full_d"],
            self.n,
            self.budget,
            model=job["model"],
            pooled=self.config.pooled_gcd,
            fast=self.config.fast_formulas,
            affine_base=self.config.affine_base,
            backend=self.config.backend,
            inverse_d=job.get("inverse_d"),
            cached_addends=self.config.cached_addends,
            normalized_table=self.config.normalized_table,
            coefficient_free=self.config.coefficient_free,
            coordinate_scheduling=self.config.coordinate_scheduling,
            final=self.config.fused_handoff
            and job["model"] == "edwards"
            and (
                (
                    prefix_index < len(self.prefix)
                    and prefix_index + 1 == len(self.prefix)
                    and (self.config.strategy == "mixed" or not self.remaining)
                )
                or (
                    prefix_index >= len(self.prefix)
                    and job["power_index"] == len(self.remaining)
                )
            ),
        )
        job["edwards_chunks"] += 1
        if result.factor:
            job.update(done=True, factor=result.factor)
        elif result.exceptional:
            self._replay(job, powers)
        elif result.mapped is not None:
            job.update(value=list(result.mapped), montgomery_only=True)
        else:
            job["full_point"] = result.point
            if job["model"] == "edwards":
                mapped, factor = self._map_full_output(result.point)
                if factor:
                    job.update(done=True, factor=factor)
                elif mapped is None:
                    self._replay(job, powers)
                else:
                    job["value"] = list(mapped)

    def _map_full_output(self, point):
        _, y, z, _ = point
        mapped = (z + y) % self.n, (z - y) % self.n
        return check_chart(mapped, self.n, self.budget)

    def _attempt(self, index):
        self.cubic_context = None
        before = self.chain_store.hits, self.chain_store.misses
        conversion = (
            self.conversion_work,
            self.conversion_wall_ns,
            self.conversion_cpu_ns,
        )
        record = super()._attempt(index)
        record.update(
            chain_cache_hits=self.chain_store.hits - before[0],
            chain_cache_misses=self.chain_store.misses - before[1],
            continuation_supported=True,
            conversion_work=self.conversion_work - conversion[0],
        )
        if self.config.trace_conversion:
            record.update(
                conversion_wall_ns=self.conversion_wall_ns - conversion[1],
                conversion_cpu_ns=self.conversion_cpu_ns - conversion[2],
            )
        return record
