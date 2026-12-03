"""Resident native auxiliary preparation for curve-package's actual parameter
streams.
"""

from . import curve_optimized_setup as reference
from .curve_families import (
    MAX_INPUT_BITS,
    CurvePackage,
    SetupOutcome,
    _NonunitError,
    digest,
)
from .curve_native import NativeFullPoints
from .native_packet import _bytes
from .native_resources import native_bulk_allowed, poll_native_budget

IDENTITY = "f2-c-gmp-auxiliary-v1"
REASONS = (
    "",
    "auxiliary doubling Y",
    "auxiliary saturated X",
    "auxiliary step H",
    "auxiliary step R",
    "batch denominator",
    "inverse denominator",
    "auxiliary bad reduction",
    "auxiliary infinity",
    "Suyama denominator",
    "singular A-2",
    "singular A+2",
    "Edwards d",
    "Edwards initial chart",
)


class NativeAuxiliaryStream(NativeFullPoints):
    """Native Jacobian state; Python retains seed/configuration identities."""

    identity = IDENTITY

    def __init__(
        self,
        n,
        seed,
        config,
        *,
        _binding=None,
        _cancel_after=0,
        _allow_even=False,
    ):
        if (
            type(n) is not int
            or not 3 <= n < 1 << MAX_INPUT_BITS
            or (not _allow_even and not n % 2)
            or type(seed) is not int
            or not 0 <= seed < 1 << 256
            or config.family not in ("suyama11", "gkl4")
        ):
            raise ValueError("invalid native CURVE_FAMILY auxiliary stream")
        super().__init__(_binding=_binding, _cancel_after=_cancel_after)
        self._n, self._seed, self._config = n, seed, config
        self._curve = (
            reference.SUYAMA if config.family == "suyama11" else reference.GKL
        )
        self._parameters = reference.AuxiliaryStream(
            n, seed, self.curve, config
        )
        self._configured = False

    # A retained native stream owns one complete modulus/family/configuration.
    # Rebinding a public attribute must not relabel its old native point state.
    @property
    def n(self):
        return self._n

    @property
    def seed(self):
        return self._seed

    @property
    def config(self):
        return self._config

    @property
    def curve(self):
        return self._curve

    @property
    def offset(self):
        return self._parameters.offset

    @property
    def step(self):
        return self._parameters.step

    def parameter(self, index):
        return self._parameters.parameter(index)

    @property
    def index(self):
        values = self.statistics()
        return values["index"] if values["current"] else None

    @property
    def previous_parameter(self):
        values = self.statistics()
        return values["parameter"] if values["current"] else None

    def _ensure_loaded(self, n, budget):
        super()._ensure_loaded(n, budget)
        if (
            self.packet.manifest.get("curve_family_auxiliary_abi") != 1
            or self.lib.ecm_curve_family_auxiliary_abi() != 1
        ):
            raise ValueError("native CURVE_FAMILY auxiliary ABI mismatch")
        if self._configured:
            return
        raw = _bytes(self.n)
        self.ffi.memmove(self._values[0].data, raw, len(raw))
        self._values[0].size = len(raw)
        flags = sum(
            (1 << index) * int(getattr(self.config, name))
            for index, name in enumerate(
                (
                    "auxiliary_reuse",
                    "lazy_auxiliary",
                    "cache_auxiliary_terms",
                    "normalize_auxiliary",
                    "inverse_first",
                )
            )
        )
        budget.consume(128)
        if self.lib.ecm_curve_family_aux_configure(
            self.context,
            self._values[0],
            int(self.config.family == "gkl4"),
            self.offset,
            self.step,
            flags,
        ):
            raise ValueError(
                "native CURVE_FAMILY auxiliary configuration refused"
            )
        self._configured = True

    def _get(self, field):
        return self.lib.ecm_curve_family_aux_get(
            self.context, field, self._atom
        )

    def statistics(self):
        """Read metadata only; native point/step coordinates stay private."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native auxiliary stream is active")
        try:
            if self.closed:
                raise RuntimeError("native auxiliary stream is closed")
            if self.context is None:
                return dict(current=False, steps=0, multiplies=0, updates=0)
            return {
                name: int(
                    self.lib.ecm_curve_family_aux_stat(self.context, field)
                )
                for name, field in (
                    ("current", 1),
                    ("index", 2),
                    ("parameter", 3),
                    ("steps", 4),
                    ("multiplies", 5),
                    ("updates", 6),
                    ("phase", 8),
                )
            }
        finally:
            self._lock.release()

    def point(self, index, budget):
        """Generate/update one exact stream point with native group work."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native auxiliary stream is active")
        begun = False
        charged = 0
        try:
            parameter = self.parameter(index)
            self._ensure_loaded(self.n, budget)
            poll_native_budget(budget, self)
            begun = True
            self.native_entries += 1
            if self.lib.ecm_curve_family_aux_begin(
                self.context, index, parameter
            ):
                raise ValueError("native auxiliary parameter/index refused")
            actions = 32 if native_bulk_allowed(budget) else 1
            while True:
                info = self._read()
                from ..execution.ecm_workers import _base_budget

                _base_budget(budget).record_incurred_work(
                    info["work"] - charged
                )
                charged = info["work"]
                self.last_info = info
                poll_native_budget(budget, self)
                if info["status"] != 1:
                    break
                status = self.lib.ecm_curve_family_step(
                    self.context, 5, actions
                )
                if status < 0 and status != -3:
                    raise ValueError("native auxiliary execution refused")
            if info["status"] in (3, 4):
                reason = int(
                    self.lib.ecm_curve_family_aux_stat(self.context, 0)
                )
                if not 0 < reason < len(REASONS):
                    raise ArithmeticError("invalid native auxiliary reason")
                factor = (
                    self._export(3, self.n) if info["status"] == 3 else self.n
                )
                if not 1 < factor <= self.n or self.n % factor:
                    raise ArithmeticError("invalid native auxiliary nonunit")
                raise _NonunitError(factor, REASONS[reason])
            if info["status"] == 5:
                raise InterruptedError("native auxiliary execution cancelled")
            if info["status"] != 2:
                raise ArithmeticError("native auxiliary arithmetic failed")
            point = tuple(self._export(field, self.n) for field in range(3))
            return point
        finally:
            try:
                if begun:
                    try:
                        info = self._read()
                        from ..execution.ecm_workers import _base_budget

                        _base_budget(budget).record_incurred_work(
                            info["work"] - charged
                        )
                        self.last_info = info
                    finally:
                        self.lib.ecm_curve_family_abort(self.context)
            finally:
                self._lock.release()


class NativeCurveSetup(NativeAuxiliaryStream):
    """Actual Suyama/GKL construction and a checked resident Edwards map.

    Successful auxiliary updates persist independently of package readiness.
    Only terminal canonical values cross the Python boundary; all construction,
    denominator recovery and mapping arithmetic stays in the native owner.
    """

    identity = "f2-c-gmp-construction-v1"

    def __init__(self, n, seed, config, **options):
        super().__init__(n, seed, config, _allow_even=True, **options)

    def _ensure_loaded(self, n, budget):
        super()._ensure_loaded(n, budget)
        if (
            self.packet.manifest.get("curve_family_construction_abi") != 1
            or self.lib.ecm_curve_family_construction_abi() != 1
        ):
            raise ValueError("native CURVE_FAMILY construction ABI mismatch")

    def _setup_get(self, field):
        return self.lib.ecm_curve_family_setup_get(
            self.context, field, self._atom
        )

    def _setup_export(self, field):
        return self._export(field, self.n, getter=self._setup_get)

    def setup_statistics(self):
        """Read package readiness and feature-entry metadata, never points."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native curve setup is active")
        try:
            if self.closed:
                raise RuntimeError("native curve setup is closed")
            names = (
                "reason",
                "phase",
                "ready",
                "point_ready",
                "family",
                "parameter",
                "entries",
                "maps",
            )
            return {
                name: 0
                if self.context is None
                else int(
                    self.lib.ecm_curve_family_setup_stat(self.context, field)
                )
                for field, name in enumerate(names)
            }
        finally:
            self._lock.release()

    def _setup_result(self, info, *, mapping):
        status = info["status"]
        if status in (3, 4):
            reason = int(self.lib.ecm_curve_family_setup_stat(self.context, 0))
            if not 0 < reason < len(REASONS):
                raise ArithmeticError("invalid native setup reason")
            factor = self._setup_export(11) if status == 3 else self.n
            if not 1 < factor <= self.n or self.n % factor:
                raise ArithmeticError("invalid native setup nonunit")
            if mapping:
                raise _NonunitError(factor, REASONS[reason])
            return SetupOutcome(
                "factor" if status == 3 else "retry",
                factor=factor if status == 3 else None,
                reason=REASONS[reason],
            ), None
        if status == 5:
            raise InterruptedError("native curve setup cancelled")
        if status != 2:
            raise ArithmeticError("native curve setup arithmetic failed")
        if mapping:
            return (
                tuple(self._setup_export(field) for field in range(6, 10)),
                self._setup_export(10),
            )
        a24, b, x, y, sigma = (self._setup_export(field) for field in range(5))
        parameter = int(self.lib.ecm_curve_family_setup_stat(self.context, 5))
        package = CurvePackage(
            self.n,
            parameter,
            sigma,
            a24,
            b,
            (x, y),
            (x, 1),
            digest([self.n, a24, b, x]),
        )
        d = self._setup_export(5) if self.config.fused_setup else None
        return SetupOutcome("usable", package=package), d

    def _execute_setup(self, budget, *, mapping, index=0, parameter=0):
        """Settle incurred work before any stoppable publication or cleanup."""
        from ..execution.ecm_workers import _base_budget

        begun, charged = False, 0
        try:
            self._ensure_loaded(self.n, budget)
            poll_native_budget(budget, self)
            begun = True
            self.native_entries += 1
            refused = (
                self.lib.ecm_curve_family_setup_map(self.context)
                if mapping
                else self.lib.ecm_curve_family_setup_begin(
                    self.context,
                    index,
                    parameter,
                    int(self.config.fused_setup),
                )
            )
            if refused:
                raise ValueError("native curve setup state/parameter refused")
            actions = 32 if native_bulk_allowed(budget) else 1
            while True:
                info = self._read()
                _base_budget(budget).record_incurred_work(
                    info["work"] - charged
                )
                charged = info["work"]
                self.last_info = info
                poll_native_budget(budget, self)
                if info["status"] != 1:
                    return self._setup_result(info, mapping=mapping)
                status = self.lib.ecm_curve_family_step(
                    self.context, 5, actions
                )
                if status < 0 and status != -3:
                    raise ValueError("native curve setup execution refused")
        finally:
            if begun:
                try:
                    info = self._read()
                    _base_budget(budget).record_incurred_work(
                        info["work"] - charged
                    )
                    self.last_info = info
                finally:
                    self.lib.ecm_curve_family_abort(self.context)

    def setup(self, index, budget):
        """Return the current Python setup outcome and optional prepared d."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native curve setup is active")
        try:
            if self.closed:
                raise RuntimeError("native curve setup is closed")
            parameter = self.parameter(index)
            # Preserve the cheap bad-prime path without loading a native image.
            if not self.n % 2:
                budget.consume(1)
                return SetupOutcome(
                    "factor", factor=2, reason="auxiliary bad reduction"
                ), None
            return self._execute_setup(
                budget, mapping=False, index=index, parameter=parameter
            )
        finally:
            self._lock.release()

    def edwards_point(self, budget):
        """Map the last usable resident package with its actual identity."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native curve setup is active")
        try:
            if self.closed:
                raise RuntimeError("native curve setup is closed")
            if self.context is None:
                raise ValueError("no usable native curve package")
            return self._execute_setup(budget, mapping=True)
        finally:
            self._lock.release()
