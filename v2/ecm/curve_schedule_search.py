"""Versioned optional curve-package coordinate scheduling and scalar-plan
reuse.
"""

from dataclasses import dataclass

from ..execution.resources import removed_arguments
from . import curve_edwards_schedule
from .curve_ablations import AblationConfig, AblationSearch


@removed_arguments(("memory_bytes",))
@dataclass(frozen=True)
class ScheduledConfig(AblationConfig):
    scheduled_edwards: bool = True
    reuse_signed_plans: bool = True

    def __post_init__(self):
        super().__post_init__()
        for name in ("scheduled_edwards", "reuse_signed_plans"):
            if type(getattr(self, name)) is not bool:
                raise TypeError("Edwards scheduling flags must be boolean")
        if self.stage_one_model != "edwards" and (
            self.scheduled_edwards or self.reuse_signed_plans
        ):
            raise ValueError("scheduling options require Edwards stage one")


class ScheduledSearch(AblationSearch):
    version = "f2-suyama11-scheduled-v3"
    config_type = ScheduledConfig

    def __init__(self, n, seed, config, budget):
        super().__init__(n, seed, config, budget)
        # Charged plans are disposable owner state, within the existing 8 MiB
        # curve-package reserve. Resume starts an empty store and retains
        # earlier charges.
        self.scalar_plans = curve_edwards_schedule.ScalarPlans()

    def _multiply(self, job, scalar):
        plan = self.scalar_plans.get(
            scalar,
            self.config.signed_width,
            self.budget,
            retain=self.config.reuse_signed_plans,
        )
        return curve_edwards_schedule.multiply(
            job["edwards_point"],
            plan,
            job["edwards_d"],
            self.n,
            self.budget,
            scheduled=self.config.scheduled_edwards,
        )

    def _attempt(self, index):
        cache = self.scalar_plans
        before = cache.hits, cache.misses, cache.unretained
        record = super()._attempt(index)
        for name, previous in zip(("hits", "misses", "unretained"), before):
            record["scalar_plan_" + name] = getattr(cache, name) - previous
        return record
