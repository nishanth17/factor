"""Opt-in complete curve package with explicit, identity-bound ablations."""

from dataclasses import dataclass
from math import gcd, prod

from ..common.utils import prime_power
from ..execution.resources import removed_arguments
from ..execution.stage_jobs import (
    new_job,
    peek_prime,
    prime_cursor,
    take_prime,
)
from . import core, curve_edwards
from .curve_families import _NonunitError, digest, parameter_for
from .curve_search import CurveSearch, SearchConfig
from .curve_setup_options import AuxiliaryStream, setup_package


@removed_arguments(("memory_bytes",))
@dataclass(frozen=True)
class AblationConfig(SearchConfig):
    """One family; setup, reuse, representation and scalar controls."""

    fast_setup: bool = True
    auxiliary_reuse: bool = True
    stage_one_model: str = "edwards"
    signed_width: int = 4

    def __post_init__(self):
        super().__post_init__()
        if self.arm != "P":
            raise ValueError("ablation options apply only to Suyama-11")
        if (
            type(self.fast_setup) is not bool
            or type(self.auxiliary_reuse) is not bool
        ):
            raise TypeError("setup flags must be boolean")
        if self.stage_one_model not in ("edwards", "montgomery"):
            raise ValueError("unsupported CURVE_FAMILY stage-one model")
        if type(self.signed_width) is not int or self.signed_width not in (
            2,
            4,
        ):
            raise ValueError("unsupported CURVE_FAMILY signed width")
        if self.stage_one_model == "montgomery" and self.signed_width != 4:
            raise ValueError(
                "signed width is inactive for incumbent Montgomery"
            )


class AblationSearch(CurveSearch):
    """Finite attempt owner; original C/P configurations stay unchanged."""

    version = "f2-suyama11-ablations-v2"
    config_type = AblationConfig

    def __init__(self, n, seed, config, budget):
        if not isinstance(config, AblationConfig):
            raise TypeError("AblationSearch requires AblationConfig")
        super().__init__(n, seed, config, budget)
        self.auxiliary = (
            AuxiliaryStream(n, seed) if config.auxiliary_reuse else None
        )

    def _setup(self, index):
        job_seed = int(digest(["f2-control-seeds-v1", self.seed, index]), 16)
        job = new_job("ecm", self.n, job_seed, self.config.b1, self.config.b2)
        parameter = parameter_for(self.seed, index)
        build = None
        if self.auxiliary is not None:

            def build(n, parameter, budget):
                return self.auxiliary.point(index, budget)

        outcome = setup_package(
            self.n,
            parameter,
            self.budget,
            fast=self.config.fast_setup,
            auxiliary=build,
        )
        job["setup_reason"] = outcome.reason
        if outcome.package is not None:
            package = outcome.package
            job.update(
                value=list(package.point), a24=package.a24, phase="stage_one"
            )
            if self.config.stage_one_model == "edwards":
                job.update(edwards_chunks=0, edwards_fallbacks=0)
                try:
                    point, d = curve_edwards.from_package(package, self.budget)
                    job.update(edwards_point=point, edwards_d=d)
                except _NonunitError as error:
                    if error.divisor < self.n:
                        job["setup_reason"] = error.name
                        return job, parameter, "factor", error.divisor
                    # A valid Montgomery point can be outside the Edwards
                    # chart. Charge conversion and keep the same curve.
                    job["edwards_fallbacks"] = 1
                    job["edwards_fallback_reason"] = "initial_chart"
        return job, parameter, outcome.status, outcome.factor

    def _recover(self, job, reason):
        """Recover the saved chunk at prime units, then retain Montgomery."""
        job["edwards_fallbacks"] += 1
        job["edwards_fallback_reason"] = reason
        job.pop("edwards_point", None)
        value = job["value"]
        for prime, power in job["powers"]:
            current = 1
            while current < power:
                self.budget.consume(prime.bit_length() + 1)
                value = core.scalar_multiply(prime, *value, self.n, job["a24"])
                current *= prime
                divisor = gcd(value[1], self.n)
                if divisor != 1:
                    job.update(
                        done=True,
                        phase="replay",
                        factor=divisor if divisor < self.n else None,
                    )
                    return
        job.update(value=list(value), powers=[])

    def _advance(self, job):
        if job["phase"] != "stage_one" or "edwards_point" not in job:
            return super()._advance(job)
        prime = (
            peek_prime(
                job["cursor"], self.context, self.budget, power_bound=job["b1"]
            )
            if len(job["powers"]) < 16
            else None
        )
        if prime is not None:
            self.budget.consume(1)
            job["powers"].append((prime, prime_power(prime, job["b1"])))
            take_prime(job["cursor"])
            return
        if not job["powers"]:
            job.update(
                phase="stage_two_setup",
                cursor=prime_cursor(job["b1"] + 1, job["b2"] + 1),
            )
            return
        scalar = prod(power for _, power in job["powers"])
        point, factor, exceptional = self._multiply(job, scalar)
        job["edwards_chunks"] += 1
        if factor is not None:
            job.update(done=True, factor=factor)
            return
        if exceptional:
            return self._recover(job, "intermediate_scale")
        mapped, factor = curve_edwards.to_montgomery(
            point, self.n, self.budget
        )
        if factor is not None:
            job.update(done=True, factor=factor)
        elif mapped is None:
            self._recover(job, "handoff_identity")
        else:
            job.update(value=list(mapped), edwards_point=point, powers=[])

    def _multiply(self, job, scalar):
        return curve_edwards.multiply(
            job["edwards_point"],
            scalar,
            job["edwards_d"],
            self.n,
            self.config.signed_width,
            self.budget,
        )
