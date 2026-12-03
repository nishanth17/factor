"""Finite, serial, opt-in curve-package first-divisor searches using current
stage jobs.

Only attempt-boundary resume is supported. An interrupted attempt is
retained as censored work and skipped on resume; no partial point is
deserialized.
"""

import random
from dataclasses import asdict, dataclass
from math import gcd

from ..common.utils import require_integer, valid_divisor
from ..execution.budget import Budget, BudgetExhaustedError
from ..execution.portfolio_config import PortfolioConfig, _execution_context
from ..execution.resources import (
    RESOURCE_VERSION,
    removed_arguments,
    require_resource_version,
)
from ..execution.stage_jobs import advance_job, new_job
from . import core
from .curve_families import (
    FAMILY_VERSION,
    MAX_INPUT_BITS,
    SAMPLING_VERSION,
    digest,
    parameter_for,
    setup_suyama11,
)
from .curve_handoff import montgomery_handoff

SEARCH_VERSION = "f2-attempt-boundaries-v1"
MAX_ATTEMPTS = 1024


@removed_arguments(("memory_bytes",))
@dataclass(frozen=True)
class SearchConfig:
    """Numerical work and finite storage, independent of unknown factors."""

    arm: str = "P"
    b1: int = 2000
    b2: int = 50_000
    attempts: int = 8
    stage: str = "complete"
    stop_on_factor: bool = True

    def __post_init__(self):
        for name in ("b1", "b2", "attempts"):
            require_integer(getattr(self, name), name, 1)
        if self.arm not in ("C", "P") or self.stage not in (
            "stage_one",
            "complete",
        ):
            raise ValueError("unknown CURVE_FAMILY arm or stage")
        if not 2 <= self.b1 <= 250_000 or not self.b1 <= self.b2 <= 13_000_000:
            raise ValueError(
                "bounds exceed the CURVE_FAMILY preparation domain"
            )
        if self.attempts > MAX_ATTEMPTS:
            raise ValueError("attempt storage cap exceeded")
        if type(self.stop_on_factor) is not bool:
            raise TypeError("stop_on_factor must be boolean")

    def production_config(self):
        # Leave eligibility, point kernels, chunk/GCD cadence and preparation
        # in the incumbent implementation. Eight planned attempts admit PRAC;
        # stopping early never retroactively changes this routing decision.
        return PortfolioConfig(
            trial_bound=2,
            rho_attempts=0,
            pm1_attempts=0,
            ecm_tiers=((self.b1, self.b2, self.attempts),),
            siqs=None,
            backend="python-int",
        )


class CurveSearch:
    """Own one finite sequence, its charges and duplicate history."""

    version = SEARCH_VERSION
    config_type = SearchConfig

    def __init__(self, n, seed, config, budget):
        if type(config) is not self.config_type:
            raise TypeError(
                "configuration does not match CURVE_FAMILY search version"
            )
        require_integer(n, "n", 3)
        require_integer(seed, "seed", 0)
        if type(n) is not int or type(seed) is not int:
            raise TypeError("CURVE_FAMILY v1 supports python-int only")
        if n.bit_length() > MAX_INPUT_BITS or seed >= 2**256:
            raise ValueError("input or seed exceeds finite domain")
        self.n, self.seed, self.config, self.budget = n, seed, config, budget
        self.identity = digest(
            [
                self.version,
                FAMILY_VERSION,
                SAMPLING_VERSION,
                RESOURCE_VERSION,
                n,
                seed,
                asdict(config),
                "python-int",
            ]
        )
        self.next_attempt = 0
        self.records = []
        self.seen = {}
        self.context = self.production = None
        self.reason = "ready"

    def _prepare(self):
        if self.context is None:
            production = self.config.production_config()
            context, programs = _execution_context({}, production, self.budget)
            self.production, self.context = production, programs or context

    def _setup(self, index):
        job_seed = int(digest(["f2-control-seeds-v1", self.seed, index]), 16)
        job = new_job("ecm", self.n, job_seed, self.config.b1, self.config.b2)
        if self.config.arm == "C":
            self.budget.consume(self.n.bit_length())
            parameter = random.Random(job_seed).randrange(6, 2**63)
            outcome = core.setup_curve(self.n, parameter)
            status = (
                "factor"
                if outcome.factor
                else ("retry" if outcome.retry else "usable")
            )
            point, a24, factor = outcome.point, outcome.a24, outcome.factor
        else:
            parameter = parameter_for(self.seed, index)
            outcome = setup_suyama11(self.n, parameter, self.budget)
            status, factor = outcome.status, outcome.factor
            package = outcome.package
            point = package.point if package else None
            a24 = package.a24 if package else None
        if status == "usable":
            job.update(value=list(point), a24=a24, phase="stage_one")
        return job, parameter, status, factor

    def _duplicate(self, job):
        a24, point = job["a24"], job["value"]
        previous = self.seen.get(a24, [])
        self.budget.consume(1 + len(previous))
        # All saved Z values are units from setup. Cross multiplication is
        # therefore an exact x-only search equality test, without inversion.
        if any(
            (point[0] * z - x * point[1]) % self.n == 0 for x, z in previous
        ):
            return True
        self.seen.setdefault(a24, []).append(tuple(point))
        return False

    def _advance(self, job):
        advance_job(job, self.budget, self.context, self.production)

    def _handoff(self, job, search_identity):
        return montgomery_handoff(
            self.n, job["a24"], job["value"], search_identity, self.budget
        )

    def _attempt(self, index):
        budget = self.budget
        start_work = budget.used
        record = dict(
            index=index,
            parameter=None,
            status="interrupted",
            phase="setup",
            usable=False,
            duplicate=False,
            stage_one_complete=False,
            factor=None,
            chain_chunks=0,
            chain_replays=0,
            term_replays=0,
            work_before=start_work,
            work_after=start_work,
            search_identity=digest([self.identity, index]),
        )
        job = None
        try:
            job, parameter, status, factor = self._setup(index)
            record.update(parameter=parameter, status=status, factor=factor)
            if status != "usable":
                return record
            record["usable"] = True
            record["duplicate"] = self._duplicate(job)
            if record["duplicate"] and self.config.arm == "P":
                record["status"] = "duplicate"
                return record
            while not job["done"]:
                budget.consume(0)
                record["phase"] = job["phase"]
                if job["phase"] == "stage_two_setup":
                    record["stage_one_complete"] = True
                    if self.config.arm == "P":
                        handoff = self._handoff(job, record["search_identity"])
                        if handoff.status != "ready":
                            record.update(
                                status=handoff.status, factor=handoff.factor
                            )
                            return record
                        job["value"] = list(handoff.point)
                    if self.config.stage == "stage_one":
                        record["status"] = "no_factor"
                        return record
                self._advance(job)
            record.update(
                factor=job["factor"],
                status=(
                    "factor"
                    if job["factor"]
                    else "saturated"
                    if job["phase"] in ("replay", "term_replay")
                    else "no_factor"
                ),
            )
            return record
        except BudgetExhaustedError:
            record.update(status="interrupted", refusal=budget.reason)
            self.reason = budget.reason
            return record
        finally:
            record["work_after"] = budget.used
            if job is not None:
                record.update(
                    chain_chunks=job.get("chain_chunks", 0),
                    chain_replays=job.get("chain_replays", 0),
                    term_replays=job.get("recovery", 0),
                )
                for name in (
                    "edwards_chunks",
                    "edwards_fallbacks",
                    "edwards_fallback_reason",
                    "setup_reason",
                ):
                    if name in job:
                        record[name] = job[name]

    def run(self, *, max_attempts=None):
        """Run a bounded prefix; pauses retain the same cumulative budget."""
        if max_attempts is not None:
            require_integer(max_attempts, "max_attempts", 1)
        if self.config.stop_on_factor and any(
            r["factor"] for r in self.records
        ):
            self.reason = "factor"
            return self.result()
        self.reason = "paused"
        try:
            self.budget.consume(0)
            self._prepare()
        except BudgetExhaustedError:
            self.reason = self.budget.reason
            return self.result()
        end = min(
            self.config.attempts,
            self.next_attempt
            + (self.config.attempts if max_attempts is None else max_attempts),
        )
        while self.next_attempt < end:
            # Commit the attempt identity before setup. Interrupted setup must
            # not become a free draw or a selective retry on later resume.
            index = self.next_attempt
            self.next_attempt += 1
            record = self._attempt(index)
            factor = record["factor"]
            if factor is not None and not valid_divisor(factor, self.n):
                raise ArithmeticError("invalid CURVE_FAMILY divisor")
            self.records.append(record)
            if record["status"] == "interrupted":
                break
            if factor and self.config.stop_on_factor:
                self.reason = "factor"
                break
        else:
            self.reason = (
                "attempts_exhausted"
                if self.next_attempt == self.config.attempts
                else "paused"
            )
        try:
            self.budget.publication()
        except BudgetExhaustedError:
            self.reason = self.budget.reason
        return self.result()

    def result(self):
        """Reconstruct exact unresolved cofactors without primality claims."""
        factor = next((r["factor"] for r in self.records if r["factor"]), None)
        parts = (factor, self.n // factor) if factor else (self.n,)
        if factor is not None and parts[0] * parts[1] != self.n:
            raise ArithmeticError("CURVE_FAMILY reconstruction failed")
        return dict(
            resource_version=RESOURCE_VERSION,
            resource_stop=self.budget.stop,
            identity=self.identity,
            reason=self.reason,
            parts=parts,
            attempts=self.next_attempt,
            usable=sum(r["usable"] for r in self.records),
            distinct_usable=sum(
                r["usable"] and not r["duplicate"] for r in self.records
            ),
            records=[dict(record) for record in self.records],
            work=self.budget.used,
        )

    def checkpoint(self):
        """Serialize only attempt boundaries, including cumulative charges."""
        charges = self.budget.charges()
        return dict(
            resource_version=RESOURCE_VERSION,
            version=self.version,
            identity=self.identity,
            n=self.n,
            seed=self.seed,
            config=asdict(self.config),
            next_attempt=self.next_attempt,
            records=self.result()["records"],
            seen=[
                [a24, [list(point) for point in points]]
                for a24, points in sorted(self.seen.items())
            ],
            budget=dict(
                seconds=self.budget.seconds,
                cpu_seconds=self.budget.cpu_seconds,
                rss_bytes=self.budget.rss_bytes,
                used=charges["work"],
                prior_wall=charges["wall"],
                prior_cpu=charges["cpu"],
            ),
        )

    @classmethod
    def from_checkpoint(cls, snapshot, *, cancelled=None):
        """Resume the same protocol with fresh, charged context preparation."""
        require_resource_version(snapshot)
        if snapshot["version"] != cls.version:
            raise ValueError("incompatible CURVE_FAMILY checkpoint version")
        config = cls.config_type(**snapshot["config"])
        budget = Budget(**snapshot["budget"], cancelled=cancelled)
        result = cls(snapshot["n"], snapshot["seed"], config, budget)
        if result.identity != snapshot["identity"]:
            raise ValueError("changed CURVE_FAMILY search identity")
        count = snapshot["next_attempt"]
        require_integer(count, "next_attempt", 0)
        records = snapshot["records"]
        if count > config.attempts or len(records) != count:
            raise ValueError("invalid CURVE_FAMILY attempt position")
        previous_work = 0
        for index, record in enumerate(records):
            if record["index"] != index or record["search_identity"] != digest(
                [result.identity, index]
            ):
                raise ValueError("invalid CURVE_FAMILY attempt identity")
            if (
                not previous_work
                <= record["work_before"]
                <= record["work_after"]
                <= budget.used
            ):
                raise ValueError("invalid CURVE_FAMILY cumulative charges")
            previous_work = record["work_after"]
            if record["factor"] is not None and not valid_divisor(
                record["factor"], result.n
            ):
                raise ValueError("invalid saved divisor")
        seen = {}
        points_count = 0
        if len(snapshot["seen"]) > count:
            raise ValueError("oversized duplicate history")
        for a24, points in snapshot["seen"]:
            if points_count + len(points) > count:
                raise ValueError("oversized duplicate history")
            require_integer(a24, "a24", 0)
            if a24 >= result.n or a24 in seen:
                raise ValueError("invalid saved curve")
            checked = []
            for point in points:
                if len(point) != 2 or any(
                    type(v) is not int or not 0 <= v < result.n for v in point
                ):
                    raise ValueError("invalid saved point")
                if gcd(point[1], result.n) != 1:
                    raise ValueError("nonunit saved setup scale")
                checked.append(tuple(point))
            seen[a24] = checked
            points_count += len(checked)
        if points_count > count:
            raise ValueError("duplicate history exceeds attempts")
        result.next_attempt = count
        result.records = [dict(record) for record in records]
        result.seen = seen
        return result
