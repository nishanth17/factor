"""Opt-in v4 packages with explicit preparation and arithmetic choices."""

from dataclasses import dataclass
from math import gcd

from ..common.utils import prime_power
from ..execution.resources import removed_arguments
from ..execution.stage_jobs import (
    new_job,
    peek_prime,
    prime_cursor,
    take_prime,
)
from . import curve_optimized_kernels as kernels
from . import curve_optimized_setup as construction
from . import curve_quotients
from .curve_ablations import AblationSearch
from .curve_families import _NonunitError, digest
from .curve_handoff import Handoff
from .curve_optimized_plans import ChunkPlans, compile_plan, scalar_product
from .curve_search import CurveSearch, SearchConfig


@removed_arguments(("memory_bytes",))
@dataclass(frozen=True)
class OptimizedConfig(SearchConfig):
    family: str = "suyama11"
    backend: str = "python-int"
    stage_one_model: str = "edwards"
    fused_setup: bool = True
    inverse_first: bool = True
    reuse_chart_gcd: bool = True
    buffered_primes: bool = True
    reuse_chunk_plans: bool = True
    auxiliary_reuse: bool = True
    reuse_parameter_map: bool = True
    lazy_auxiliary: bool = True
    cache_auxiliary_terms: bool = True
    normalize_auxiliary: bool = False
    sparse_digits: bool = True
    table_readdition: bool = True
    seed_leading: bool = True
    normalized_table: bool = False
    pooled_gcd: bool = False
    trusted_points: bool = False
    direct_handoff: bool = False
    coefficient_free: bool = False
    tripling: bool = True
    signed_width: int = 4
    window: str = "fixed"
    scalar_strategy: str = "binary"
    chunk_size: int = 16
    differential_formula: str = "standard"
    normalize_difference: bool = False
    native_first_double: bool = True
    balanced_products: bool = True

    def __post_init__(self):
        super().__post_init__()
        if self.arm != "P" or self.stage_one_model not in (
            "edwards",
            "quotient",
            "cd",
        ):
            raise ValueError("unsupported v4 point model")
        for name in (
            "fused_setup",
            "inverse_first",
            "reuse_chart_gcd",
            "buffered_primes",
            "reuse_chunk_plans",
            "auxiliary_reuse",
            "reuse_parameter_map",
            "lazy_auxiliary",
            "cache_auxiliary_terms",
            "normalize_auxiliary",
            "sparse_digits",
            "table_readdition",
            "seed_leading",
            "normalized_table",
            "pooled_gcd",
            "trusted_points",
            "direct_handoff",
            "coefficient_free",
            "tripling",
            "normalize_difference",
            "native_first_double",
            "balanced_products",
        ):
            if type(getattr(self, name)) is not bool:
                raise TypeError("v4 ablation flags must be boolean")
        if self.family not in (
            "suyama11",
            "gkl4",
            "cd",
        ) or self.backend not in ("python-int", "gmpy2"):
            raise ValueError("unsupported v4 curve family or backend")
        if (
            type(self.signed_width) is not int
            or not 2 <= self.signed_width <= 7
        ):
            raise ValueError("signed width must be between two and seven")
        if type(self.chunk_size) is not int or self.chunk_size not in (
            0,
            16,
            32,
            64,
            128,
            256,
            1024,
        ):
            raise ValueError(
                "unsupported prime chunk size; zero denotes whole stage"
            )
        if self.window not in (
            "fixed",
            "fractional",
        ) or self.scalar_strategy not in ("binary", "mixed23"):
            raise ValueError("unknown scalar certificate strategy")
        if self.scalar_strategy == "mixed23" and (
            self.window != "fixed" or self.signed_width != 2
        ):
            raise ValueError(
                "mixed 2/3 uses only the base point, with width two"
            )
        if self.direct_handoff and not self.trusted_points:
            raise ValueError(
                "direct output requires the internal trusted-point path"
            )
        if self.normalize_auxiliary and not self.auxiliary_reuse:
            raise ValueError("auxiliary normalization requires step reuse")
        if (self.family == "cd") != (self.stage_one_model == "cd"):
            raise ValueError(
                "Cd family and native Kummer model must be selected together"
            )
        if self.family == "cd" and self.auxiliary_reuse:
            raise ValueError(
                "Cd uses direct point supply, without an auxiliary stream"
            )
        if self.differential_formula not in ("standard", "squares"):
            raise ValueError("uncertified differential formula")
        if self.stage_one_model != "edwards" and (
            self.scalar_strategy != "binary"
            or self.window != "fixed"
            or self.signed_width != 4
            or not self.seed_leading
            or self.normalized_table
            or self.coefficient_free
            or self.direct_handoff
        ):
            raise ValueError(
                "Kummer models require their binary ladder controls"
            )


class OptimizedSearch(CurveSearch):
    """A search-owned bound schedule and checked full-point arithmetic path."""

    version = "f2-optimized-packages-v4"
    config_type = OptimizedConfig
    setup_api = construction
    quotient_api = curve_quotients
    point_kernels = kernels

    def __init__(self, n, seed, config, budget):
        super().__init__(n, seed, config, budget)
        self.stream = None
        self.chunk_plans = ChunkPlans()

    def _prepare(self):
        if self.stream is None:
            self.budget.consume(64)
            if self.config.backend == "gmpy2":
                # Import only after explicit backend selection and admission.
                import gmpy2

                if not callable(gmpy2.mpz):
                    raise RuntimeError(
                        "gmpy2 integer arithmetic is unavailable"
                    )
            curve = {
                "suyama11": self.setup_api.SUYAMA,
                "gkl4": self.setup_api.GKL,
                "cd": self.quotient_api.CD_STREAM,
            }[self.config.family]
            self.stream = self.setup_api.AuxiliaryStream(
                self.n, self.seed, curve, self.config
            )
        super()._prepare()

    def _setup(self, index):
        job_seed = int(digest(["f2-control-seeds-v1", self.seed, index]), 16)
        job = new_job("ecm", self.n, job_seed, self.config.b1, self.config.b2)
        parameter = self.stream.parameter(index)
        if self.config.family == "cd":
            outcome = self.quotient_api.setup_cd(
                self.n,
                parameter,
                self.budget,
                inverse_first=self.config.inverse_first,
            )
            d = None
        else:
            outcome, d = self.setup_api.setup(
                self.n, index, self.stream, self.config, self.budget
            )
        job["setup_reason"] = outcome.reason
        if outcome.package is not None:
            package = outcome.package
            job.update(
                value=list(package.point),
                a24=package.a24,
                phase="stage_one",
                edwards_chunks=0,
                edwards_fallbacks=0,
                v4_chunk=0,
                v4_curve_verified=True,
            )
            try:
                if self.config.stage_one_model == "cd":
                    point, d = package.point, package.a24
                else:
                    point, d = self.setup_api.edwards_point(
                        package,
                        d,
                        self.budget,
                        inverse_first=self.config.inverse_first,
                    )
                    if self.config.stage_one_model == "quotient":
                        package, point, d = self.quotient_api.quotient_package(
                            package,
                            point,
                            d,
                            self.budget,
                            inverse_first=self.config.inverse_first,
                        )
                        job.update(value=list(package.point), a24=package.a24)
                job.update(edwards_point=point, edwards_d=d)
            except _NonunitError as error:
                if error.divisor < self.n:
                    job["setup_reason"] = error.name
                    return job, parameter, "factor", error.divisor
                if self.config.stage_one_model == "quotient":
                    job["setup_reason"] = "quotient_chart"
                    return job, parameter, "retry", None
                job.update(
                    edwards_fallbacks=1,
                    edwards_fallback_reason="initial_chart",
                )
        return job, parameter, outcome.status, outcome.factor

    def _collect(self, job, limit):
        cursor = job["cursor"]
        prime = peek_prime(
            cursor, self.context, self.budget, power_bound=job["b1"]
        )
        if prime is None:
            return False
        count = min(
            limit - len(job["powers"]), len(cursor["values"]) - cursor["index"]
        )
        if not self.config.buffered_primes:
            count = 1
        self.budget.consume(count)
        read_powers = getattr(self.context, "power_values", None)
        powers = (
            read_powers(
                cursor["left"],
                cursor["next"],
                job["b1"],
                cursor["index"],
                count,
            )
            if self.config.buffered_primes and read_powers is not None
            else None
        )
        for position in range(count):
            prime = cursor["values"][cursor["index"]]
            power = (
                powers[position]
                if powers is not None
                else prime_power(prime, job["b1"])
            )
            job["powers"].append((prime, power))
            take_prime(cursor)
        return True

    def _advance(self, job):
        if job["phase"] != "stage_one" or "edwards_point" not in job:
            return super()._advance(job)
        index, plan = job["v4_chunk"], None
        if not job["powers"] and self.config.reuse_chunk_plans:
            cached = self.chunk_plans.get(index, self.budget)
            if cached is not None:
                plan, job["powers"] = cached
                # The cache is bound to this owner's immutable B1/chunk recipe.
                # Resume rebuilds it. If a later miss/fallback occurs, sieve
                # from the exact next integer with a fresh buffer.
                job["cursor"] = prime_cursor(
                    job["powers"][-1][0] + 1, job["b1"] + 1
                )
        if plan is None:
            limit = self.config.chunk_size or 65536
            if len(job["powers"]) < limit and self._collect(job, limit):
                return
            if not job["powers"]:
                self._stage_two(job)
                return
            final = (
                peek_prime(
                    job["cursor"],
                    self.context,
                    self.budget,
                    power_bound=job["b1"],
                )
                is None
            )
            scalar = scalar_product(
                job["powers"],
                self.budget,
                balanced=self.config.balanced_products,
            )
            plan = compile_plan(scalar, self.config, self.budget)
            self.chunk_plans.put(
                index,
                plan,
                job["powers"],
                self.budget,
                retain=self.config.reuse_chunk_plans,
            )
            if final and index < len(self.chunk_plans.records):
                self.chunk_plans.final_index = index
        else:
            final = self.chunk_plans.final_index == index
        if self.config.stage_one_model == "edwards":
            result = self.point_kernels.multiply(
                job["edwards_point"],
                plan,
                job["edwards_d"],
                self.n,
                self.config,
                self.budget,
                final=final,
            )
        else:
            result = self.quotient_api.multiply(
                job["edwards_point"],
                plan,
                job["edwards_d"],
                self.n,
                self.config,
                self.budget,
            )
        job["edwards_chunks"] += 1
        job["v4_chunk"] += 1
        if result.factor is not None:
            job.update(done=True, factor=result.factor)
        elif result.exceptional:
            self._recover(job, "v4_scale_or_chart")
        else:
            job.update(value=list(result.mapped), powers=[])
            if result.point is None:
                job.pop("edwards_point", None)
            else:
                job["edwards_point"] = result.point
            if final:
                self._stage_two(job)

    def _stage_two(self, job):
        job.update(
            phase="stage_two_setup",
            cursor=prime_cursor(job["b1"] + 1, job["b2"] + 1),
        )

    def _recover(self, job, reason):
        return AblationSearch._recover(self, job, reason)

    def _handoff(self, job, search_identity):
        if not self.config.trusted_points or not job.get("v4_curve_verified"):
            return super()._handoff(job, search_identity)
        # The private job is constructed and checked here, never restored from
        # a serialized point. Scalar operations do not change its discriminant.
        self.budget.consume(6)
        x, z = job["value"]
        for coordinate in (z, x):
            divisor = gcd(coordinate, self.n)
            if 1 < divisor < self.n:
                return Handoff(
                    "factor",
                    self.n,
                    job["a24"],
                    None,
                    search_identity,
                    divisor,
                )
        status = "saturated" if z == 0 else "low_order" if x == 0 else "ready"
        return Handoff(
            status,
            self.n,
            job["a24"],
            (x, z) if status == "ready" else None,
            search_identity,
        )

    def _attempt(self, index):
        store = self.chunk_plans
        before = store.hits, store.misses, store.unretained
        record = super()._attempt(index)
        record["formula_model"] = self.config.stage_one_model
        if "edwards_chunks" in record:
            record["formula_chunks"] = record.pop("edwards_chunks")
        for name, previous in zip(("hits", "misses", "unretained"), before):
            record["chunk_plan_" + name] = getattr(store, name) - previous
        return record
