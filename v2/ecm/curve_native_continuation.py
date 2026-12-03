"""Classical native continuation of actual checked curve-package
Montgomery/cubic state.

The imported-state binding reuses the native classical continuation. The
separate state producer exports checked boundaries for polynomial
continuation.
"""

from dataclasses import dataclass
from threading import Lock

from ..execution import stage_jobs
from .native_curve import PHASES, NativeCurvePacket
from .native_packet import _bytes


@dataclass(frozen=True)
class _ImportedCurve:
    n: int
    point: tuple
    coefficient: int
    beta: int
    model: str
    family: str


class _ImportedPacket(NativeCurvePacket):
    source_phase = "stage_two_setup"

    def __init__(self, **options):
        super().__init__(_feature="curve_family", **options)
        self.imports = 0

    def _binding_identity(self, job, config):
        return super()._binding_identity(job, config) + (
            job["curve_family_source"],
        )

    @staticmethod
    def _curve_parameter(job):
        return None

    def chain_hint(self, budget):
        # Stage one is complete; retain only stage-two prime/index data.
        return 0

    def _start_job(self, job, budget, context, config):
        from ..execution.ecm_workers import _base_budget

        source = job["curve_family_source"]
        if (
            type(source) is not _ImportedCurve
            or job["phase"] != self.source_phase
            or job["n"] != source.n
            or tuple(job["value"]) != source.point
            or self.manifest.get("curve_family_continuation_abi") != 1
            or self.lib.ecm_curve_family_continuation_abi() != 1
        ):
            raise ValueError(
                "native CURVE_FAMILY continuation source/capability refused"
            )
        budget.consume(640)
        for index, value in enumerate(
            (source.n, *source.point, source.coefficient, source.beta)
        ):
            raw = _bytes(value)
            self.ffi.memmove(self.inputs[index].data, raw, len(raw))
            self.inputs[index].size = len(raw)
        self.input_cache = [None] * 5
        self.pair[0] = 0
        try:
            status = self._begin_import(job, source, config)
        finally:
            # Import GCDs happened even if admission refuses the point.
            incurred = int(self.pair[0])
            _base_budget(budget).record_incurred_work(incurred)
            self.charged = incurred
        self._status(status)
        self._status(
            self.lib.ecm_curve_options(
                self.context, int(self.atomic_actions), int(self.phase_clocks)
            )
        )
        self.imports += 1

    def _begin_import(self, job, source, config):
        return self.lib.ecm_curve_family_continuation_begin(
            self.context,
            self.inputs,
            int(source.model == "cubic"),
            job["b1"],
            job["b2"],
            config.chunk_size,
            config.gcd_batch,
            config.segment_size,
            self.pair,
        )


class _PreparedPacket(_ImportedPacket):
    source_phase = "stage_one"

    def chain_hint(self, budget):
        return NativeCurvePacket.chain_hint(self, budget)

    def _begin_import(self, job, source, config):
        if (
            source.model != "montgomery"
            or self.manifest.get("curve_family_prepared_abi") != 1
            or self.lib.ecm_curve_family_prepared_abi() != 1
        ):
            raise ValueError("native prepared stage-one capability refused")
        return self.lib.ecm_curve_family_prepared_begin(
            self.context,
            self.inputs,
            job["b1"],
            job["b2"],
            config.chunk_size,
            config.gcd_batch,
            config.segment_size,
            self.pair,
        )

    def _start_job(self, job, budget, context, config):
        super()._start_job(job, budget, context, config)
        # Saved canonical cursor/power buffers need decoded record entries.
        # As in the incumbent restore path, opaque native-only plans are
        # reserved for fresh work rather than Python canonical restoration.
        self.plan = stage_jobs.stage_one_plan(job, context, budget)
        self.restore(job, budget)
        # Canonical restore resets the native counter. Import checks were
        # already settled above and must not be debited a second time.
        self.charged = 0


class NativeContinuation:
    """Retained classical stage-two owner for checked actual curve state."""

    identity = "f2-c-gmp-classical-continuation-v1"
    packet_type = _ImportedPacket

    def __init__(self, *, atomic=False):
        if type(atomic) is not bool:
            raise ValueError("atomic continuation flag must be boolean")
        self.packet = self.packet_type()
        self.packet.atomic_actions = atomic
        self._lock = Lock()
        self.closed = False
        self.last_phase = None

    def run(
        self,
        n,
        point,
        coefficient,
        b1,
        b2,
        budget,
        context,
        config,
        *,
        beta=1,
        model="montgomery",
        family="fixture",
    ):
        """Run classical continuation without Suyama setup or stage one."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native continuation is active")
        try:
            if self.closed:
                raise RuntimeError("native continuation is closed")
            self.last_phase = None
            if (
                type(n) is not int
                or not 3 <= n < 2**1024
                or not n % 2
                or type(point) is not tuple
                or len(point) != 2
                or any(
                    type(v) is not int or not 0 <= v < n
                    for v in (*point, coefficient, beta)
                )
                or type(b1) is not int
                or type(b2) is not int
                or not 2 <= b1 <= b2 < 2**32
                or model not in ("montgomery", "cubic")
                or (model == "montgomery" and beta != 1)
                or type(family) is not str
                or not family
                or len(family) > 64
            ):
                raise ValueError("invalid native continuation import")
            source = _ImportedCurve(n, point, coefficient, beta, model, family)
            job = stage_jobs.new_job("ecm", n, 0, b1, b2)
            job.update(
                phase="stage_two_setup",
                value=list(point),
                a24=coefficient if model == "montgomery" else 0,
                cursor=stage_jobs.prime_cursor(b1 + 1, b2 + 1),
                curve_family_source=source,
            )
            try:
                while not job["done"]:
                    self.packet.advance_job(job, budget, context, config)
                return job
            finally:
                try:
                    if (
                        self.packet.canonical_ready
                        and self.packet.job is not None
                    ):
                        self.packet.settle(budget)
                        self.last_phase = PHASES[int(self.packet.info.phase)]
                finally:
                    self.packet.discard(sync=False)
        finally:
            self._lock.release()

    @property
    def native_entries(self):
        return self.packet.imports

    def close(self):
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("cannot close active native continuation")
        try:
            self.packet.close()
            self.closed = True
        finally:
            self._lock.release()

    def __getstate__(self):
        raise TypeError("checkpoint canonical state, never native pointers")

    def __enter__(self):
        if self.closed:
            raise RuntimeError("native continuation is closed")
        return self

    def __exit__(self, *exception):
        self.close()


class NativePreparedStageOne(NativeContinuation):
    """Resume actual canonical Montgomery work up to its checked handoff."""

    identity = "f2-c-gmp-prepared-stage-one-v1"
    packet_type = _PreparedPacket

    def run(self, job, budget, context, config, *, family="fixture"):
        """Run remaining stage one, never setup or continuation arithmetic."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native prepared stage one is active")
        try:
            if self.closed:
                raise RuntimeError("native prepared stage one is closed")
            self.last_phase = None
            point = tuple(job["value"])
            n, a24, b1, b2 = (job[k] for k in ("n", "a24", "b1", "b2"))
            if (
                job["phase"] != "stage_one"
                or job["done"] is not False
                or "curve_family_source" in job
                or type(n) is not int
                or not 3 <= n < 2**1024
                or not n % 2
                or len(point) != 2
                or any(
                    type(v) is not int or not 0 <= v < n for v in (*point, a24)
                )
                or type(b1) is not int
                or type(b2) is not int
                or not 2 <= b1 <= b2 < 2**32
                or type(family) is not str
                or not family
                or len(family) > 64
            ):
                raise ValueError("invalid native prepared stage-one import")
            job["curve_family_source"] = _ImportedCurve(
                n, point, a24, 1, "montgomery", family
            )
            try:
                while not job["done"]:
                    self.packet.advance_job(job, budget, context, config)
                    if job["done"]:
                        self.packet.sync(allow_result=True, compact=False)
                    if self.packet._read().phase == 3:
                        # One canonical export at the model/handoff boundary,
                        # after the native slice and coarse segment both stop.
                        self.packet.sync(allow_result=False)
                        break
                return job
            finally:
                try:
                    if (
                        self.packet.canonical_ready
                        and self.packet.job is not None
                    ):
                        self.packet.settle(budget)
                        self.last_phase = PHASES[int(self.packet.info.phase)]
                finally:
                    self.packet.discard(sync=False)
                    job.pop("curve_family_source", None)
        finally:
            self._lock.release()
