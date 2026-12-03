"""curve-package-owned producers observing actual native setup and stage-one
boundaries.

These opt-in wrappers inherit the original search
version/configuration/RNG. Their export/checkpoint namespace is separate;
existing owners are unchanged.
"""

import json
from dataclasses import asdict

from ..execution.budget import BudgetExhaustedError
from .curve_native_optimized_search import NativeOptimizedSearch
from .curve_native_search import NativeChainSearch
from .curve_state import (
    VERSION,
    StageOneExport,
    build_identity,
    load_export,
    producer_source,
)
from .curve_state_coverage import (
    canonical,
    digest,
    make_plan,
    program_identity,
)

CHECKPOINT_VERSION = "f2-state-producer-checkpoint-v1"


def _plain(value):
    """Copy canonical metadata, excluding contexts and native pointers."""
    return json.loads(canonical(value))


def _position(job):
    return [job.get("prefix_index", 0), job.get("power_index", 0)]


def _mode(job, default="edwards"):
    if job.get("cubic_only"):
        return "cubic-xz"
    if (
        job.get("montgomery_only")
        or "edwards_point" not in job
        and "model" not in job
    ):
        return "montgomery-xz"
    return job.get("model", default)


def _boundary_identity(job, default_model):
    return digest(
        dict(
            value=job.get("value"),
            full=job.get("full_point", job.get("edwards_point")),
            mode=_mode(job, default_model),
            phase=job["phase"],
        )
    )


class _Capture:
    package = None

    def __init__(self, n, seed, config, budget):
        budget.consume(1)
        if type(n) is not int or not 3 <= n < 2**512 or not n % 2:
            raise ValueError(
                "CURVE_FAMILY/POLYNOMIAL producer requires odd 3..512-bit N"
            )
        if config.stage != "stage_one":
            raise ValueError(
                "CURVE_FAMILY producer must stop before continuation"
            )
        super().__init__(n, seed, config, budget)
        self._exports = []
        self._capture = self._active_job = None
        self._export_plan = self._export_source = self._export_build = None
        original = self.setup_api.edwards_point

        def capture_edwards(*args, **kwargs):
            result = original(*args, **kwargs)
            if self._capture is not None:
                # The full original point still exists here, before a v4
                # quotient conversion can replace the local variable.
                self.budget.consume(8)
                self._capture["setup_edwards"] = [list(result[0]), result[1]]
            return result

        self.setup_api.edwards_point = capture_edwards

    def _prepare(self):
        super()._prepare()
        if self._export_plan is None:
            self._export_source = producer_source(self.budget)
            self._export_build = build_identity(self.budget)
            self._export_plan = make_plan(self, self.package)

    def _setup(self, index):
        job, parameter, status, factor = super()._setup(index)
        if self._capture is not None:
            self.budget.consume(32)
            self._capture["setup_charges"] = self.budget.charges()
            self._capture["parameter"] = parameter
            self._capture["job_seed"] = job["seed"]
            if status == "usable":
                model = job.get(
                    "model",
                    self.config.stage_one_model
                    if self.package == "optimized-v4"
                    else "edwards",
                )
                full = job.get("full_point", job.get("edwards_point"))
                a, d = (
                    job.get("full_a"),
                    job.get("full_d", job.get("edwards_d")),
                )
                intermediate = self._capture.get("setup_edwards")
                if intermediate is not None:
                    full, d = intermediate
                    a = self.n - 1
                package = getattr(self.setup_api, "package", None)
                self._capture["original"] = dict(
                    model=model,
                    full=list(full) if full is not None else None,
                    a=a,
                    d=d,
                    mapped=list(job["value"]) if "a24" in job else None,
                    a24=job.get("a24"),
                    constructor=asdict(package)
                    if package is not None
                    else None,
                )
        return job, parameter, status, factor

    def _compiled_program(self, key, build):
        program = super()._compiled_program(key, build)
        if self._capture is not None:
            identity = program_identity(program, self.budget)
            self._capture["programs"][identity] = str(key[0])
        return program

    def _v4_program(self):
        if self._capture is not None:
            self.budget.consume(len(self._active_job["powers"]))
            self._capture["pending_v4"] = _plain(self._active_job["powers"])

    def _edwards_multiply(self, *args, **kwargs):
        self._v4_program()
        return super()._edwards_multiply(*args, **kwargs)

    def _kummer_multiply(self, *args, **kwargs):
        self._v4_program()
        return super()._kummer_multiply(*args, **kwargs)

    def _advance(self, job):
        if self._capture is None:
            return super()._advance(job)
        if job["phase"] != "stage_one":
            raise ArithmeticError(
                "CURVE_FAMILY producer attempted continuation work"
            )
        capture = self._capture
        covered = capture["covered"]
        before = [*_position(job), covered]
        model = (
            self.config.stage_one_model
            if self.package == "optimized-v4"
            else "edwards"
        )
        prior_mode = _mode(job, model)
        prior_fallbacks = job.get("edwards_fallbacks", 0)
        input_identity = _boundary_identity(job, model)
        prepared = (
            self.package == "optimized-v4" and "edwards_point" not in job
        )
        prepared_input = (
            _plain(
                dict(
                    cursor=job.get("cursor"),
                    powers=job.get("powers"),
                )
            )
            if prepared
            else None
        )
        capture["pending_v4"] = None
        self._active_job = job
        try:
            result = super()._advance(job)
        finally:
            self._active_job = None
        powers = []
        if self.package == "optimized-v4" and not job["done"]:
            if prepared and job["phase"] == "stage_two_setup":
                if self.native_prepared.last_phase != "stage_two_setup":
                    raise ArithmeticError(
                        "prepared native stage one did not stop exactly"
                    )
                powers = self._export_plan["powers"][covered:]
                # Bind the actual imported cursor/pending powers, not a Boolean
                # inferred from the final point. Component admission verifies
                # this native public-plan restoration and zero stage-two work.
                capture["programs"][
                    digest(
                        [
                            "native-prepared",
                            prepared_input,
                            self.native_source,
                            asdict(self.production),
                        ]
                    )
                ] = "native-prepared"
            elif capture["pending_v4"] is not None:
                powers = capture["pending_v4"]
            if (
                powers
                != self._export_plan["powers"][covered : covered + len(powers)]
            ):
                raise ArithmeticError(
                    "actual v4 scalar coverage differs from prime plan"
                )
            covered += len(powers)
            capture["covered"] = covered
        event = dict(
            before=before,
            after=[*_position(job), covered],
            powers=powers,
            mode_before=prior_mode,
            mode_after=_mode(job, model),
            input=input_identity,
            output=_boundary_identity(job, model),
            recovery=job.get("edwards_fallbacks", 0) - prior_fallbacks,
            done=job["done"],
            factor=job["factor"],
            prepared=prepared_input,
        )
        self.budget.consume(128 + len(canonical(event)))
        capture["events"].append(event)
        return result

    def _handoff(self, job, search_identity):
        result = super()._handoff(job, search_identity)
        if self._capture is not None:
            self.budget.consume(32)
            self._capture["boundary"] = result.status
            if result.status == "ready":
                cubic = getattr(self, "cubic_context", None)
                self._capture["completed"] = dict(
                    model="cubic-xz" if cubic else "montgomery-xz",
                    point=list(result.point),
                    a24=None if cubic else job["a24"],
                    alpha=cubic.alpha if cubic else None,
                    beta=cubic.beta if cubic else None,
                )
        return result

    def _attempt(self, index):
        self._capture = dict(
            before=self.budget.charges(),
            original=None,
            programs={},
            events=[],
            covered=0,
            completed=None,
            boundary=None,
        )
        record = None
        try:
            record = super()._attempt(index)
            capture = self._capture
            status = (
                "ready" if capture["boundary"] == "ready" else record["status"]
            )
            if record["status"] == "interrupted":
                self._exports.append(None)
                return record
            events = capture["events"]
            coverage = dict(
                plan=self._export_plan,
                plan_identity=digest(self._export_plan),
                events=events,
                trace_identity=digest(events),
                end=events[-1]["after"] if events else [0, 0, 0],
                complete=bool(record["stage_one_complete"]),
            )
            factor = record["factor"]
            data = dict(
                version=VERSION,
                resource_version=capture["before"]["resource_version"],
                producer=dict(
                    source=self._export_source,
                    arithmetic=self.native_source,
                    backend="native-gmp",
                    build=self._export_build,
                ),
                package=self.package,
                config=asdict(self.config),
                n=self.n,
                seed=self.seed,
                index=index,
                parameter=record["parameter"],
                owner_identity=self.identity,
                search_identity=record["search_identity"],
                job_seed=capture.get("job_seed"),
                original=capture["original"],
                completed=capture["completed"] if status == "ready" else None,
                coverage=coverage,
                programs=capture["programs"],
                status=status,
                factor=factor,
                parts=[factor, self.n // factor] if factor else [self.n],
                records_before=_plain(self.records),
                charges=dict(
                    before=capture["before"],
                    setup=capture.get("setup_charges", capture["before"]),
                    end=self.budget.charges(),
                ),
                native_entries=record["native_entries"],
                continuation_entries=self.native_continuation.native_entries,
                resume=dict(next_attempt=index + 1, record=dict(record)),
            )
            self.budget.consume(2048 + len(canonical(data)))
            data["charges"]["end"] = self.budget.charges()
            data["resume"]["record"]["work_after"] = self.budget.used
            state = StageOneExport(canonical(data))
            # Refuse before exposing a completed state if observation stops
            # after arithmetic. The draw remains censored/skipped on resume.
            self.budget.publication()
            self._exports.append(state)
        except BudgetExhaustedError:
            if record is None:
                raise
            record.update(status="interrupted", refusal=self.budget.reason)
            self.reason = self.budget.reason
            self._exports.append(None)
        finally:
            if record is not None:
                record["work_after"] = self.budget.used
            self._capture = None
        return record

    def export_state(self, index):
        """Return an issued state only at a quiescent attempt boundary."""
        if not self._run_lock.acquire(blocking=False):
            raise RuntimeError("cannot export an active CURVE_FAMILY producer")
        try:
            if self.closed:
                raise RuntimeError("CURVE_FAMILY producer is closed")
            self.budget.consume(1)
            if type(index) is not int or not 0 <= index < len(self._exports):
                raise ValueError("no completed export for this attempt")
            state = self._exports[index]
            if state is None:
                raise ValueError(
                    "interrupted CURVE_FAMILY attempt has no exported point"
                )
            return state
        finally:
            self._run_lock.release()

    def checkpoint(self):
        from .curve_search import CurveSearch

        if not self._run_lock.acquire(blocking=False):
            raise RuntimeError(
                "cannot checkpoint an active CURVE_FAMILY producer"
            )
        try:
            if self.closed:
                raise RuntimeError("CURVE_FAMILY producer is closed")
            return self._checkpoint(CurveSearch.checkpoint(self))
        finally:
            self._run_lock.release()

    def _checkpoint(self, search):
        states = [
            None
            if state is None
            else dict(identity=state.identity, data=json.loads(state.document))
            for state in self._exports
        ]
        data = dict(
            version=CHECKPOINT_VERSION,
            source=producer_source(self.budget, incurred=True),
            package=self.package,
            search=search,
            states=states,
        )
        # Checkpoint serialization is incurred work, even after a root stop.
        self.budget.record_incurred_work(len(canonical(data)))
        charges = self.budget.charges()
        search["budget"].update(
            used=charges["work"],
            prior_wall=charges["wall"],
            prior_cpu=charges["cpu"],
        )
        return dict(data=data, identity=digest(data))

    @classmethod
    def from_checkpoint(cls, snapshot, *, expected_identity, budget):
        budget.consume(64 + len(canonical(snapshot)))
        if type(snapshot) is not dict or set(snapshot) != {"data", "identity"}:
            raise ValueError(
                "expected the versioned CURVE_FAMILY producer checkpoint"
            )
        data = snapshot["data"]
        if (
            digest(data) != expected_identity
            or snapshot["identity"] != expected_identity
        ):
            raise ValueError(
                "CURVE_FAMILY producer checkpoint corruption refused"
            )
        if data["version"] != CHECKPOINT_VERSION or (
            data["source"] != producer_source(budget)
            or data["package"] != cls.package
        ):
            raise ValueError("changed CURVE_FAMILY producer checkpoint source")
        saved_budget = data["search"]["budget"]
        for key in ("seconds", "cpu_seconds", "rss_bytes"):
            saved, requested = saved_budget[key], getattr(budget, key)
            if saved is not None and (requested is None or requested > saved):
                raise ValueError(
                    "resume cannot enlarge the original CURVE_FAMILY grant"
                )
        owner = super().from_checkpoint(
            data["search"], cancelled=budget.cancelled
        )
        temporary = owner.budget
        try:
            history = temporary.charges()
            budget.restore_charges(
                work=history["work"], wall=history["wall"], cpu=history["cpu"]
            )
            owner.budget = budget
            if len(data["states"]) != owner.next_attempt:
                raise ValueError(
                    "CURVE_FAMILY export/attempt position mismatch"
                )
            for index, item in enumerate(data["states"]):
                if item is None:
                    if owner.records[index]["status"] != "interrupted":
                        raise ValueError(
                            "missing completed CURVE_FAMILY export"
                        )
                    owner._exports.append(None)
                else:
                    state = load_export(item["data"], item["identity"], budget)
                    if (
                        item["data"]["index"] != index
                        or item["data"]["owner_identity"] != owner.identity
                    ):
                        raise ValueError("changed CURVE_FAMILY export history")
                    owner._exports.append(state)
        except BaseException:
            owner.close()
            raise
        finally:
            temporary.close()
        return owner


class ChainStateProducer(_Capture, NativeChainSearch):
    """Capture the actual v5 full/mixed/general-a native search boundary."""

    package = "exact-chains-v5"


class OptimizedStateProducer(_Capture, NativeOptimizedSearch):
    """Capture actual v4 Edwards/quotient/Cd and fallback boundaries."""

    package = "optimized-v4"
