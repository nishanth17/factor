"""Finite JKL setup and checked general-a/Hessian images in ordinary GMP."""

from . import curve_jkl as catalogue
from .curve_cubic_continuation import CubicImage
from .curve_families import CurvePackage, _NonunitError, _units, digest
from .curve_native import NativeFullPoints
from .native_packet import _bytes
from .native_resources import native_bulk_allowed, poll_native_budget

REASONS = (
    "",
    "characteristic",
    "discriminant",
    "formula coordinate",
    "formula scale",
    "batch denominator",
    "Montgomery discriminant",
    "cubic beta",
    "cubic discriminant",
    "cubic starting point",
)
# Static catalogue metadata for the ineligible even-input characteristic exit.
# Eligible repeated setup and map arithmetic is performed entirely in C.
SINGULAR = {
    "edwards": tuple(a * d * (a - d) for _, _, a, d, *_ in catalogue.EDWARDS),
    "hessian": tuple(
        a * (27 * a - d**3) for _, _, a, d, *_ in catalogue.HESSIAN
    ),
}


class NativeModels(NativeFullPoints):
    """Native finite setup/maps; the inherited full-point core stays usable."""

    identity = "f2-c-gmp-models-v1"

    def _ensure_loaded(self, n, budget):
        super()._ensure_loaded(n, budget)
        if (
            self.packet.manifest.get("curve_family_models_abi") != 1
            or self.lib.ecm_curve_family_models_abi() != 1
        ):
            raise ValueError("native CURVE_FAMILY model ABI mismatch")

    def _model_get(self, field):
        return self.lib.ecm_curve_family_models_get(
            self.context, field, self._atom
        )

    def _model_export(self, field, n):
        return self._export(field, n, getter=self._model_get)

    def _store(self, values):
        for index, value in enumerate(values):
            raw = _bytes(value)
            self.ffi.memmove(self._values[index].data, raw, len(raw))
            self._values[index].size = len(raw)

    def _validate(self, n, point=(), coefficients=()):
        if self.closed:
            raise RuntimeError("native model owner is closed")
        if (
            type(n) is not int
            or not 3 <= n < 2**1024
            or type(point) is not tuple
            or any(
                type(v) is not int or not 0 <= v < n
                for v in (*point, *coefficients)
            )
        ):
            raise ValueError("invalid canonical native model input")

    def _run_model(self, n, budget, begin, publish):
        """Settle all completed native work before a stoppable publication."""
        from ..execution.ecm_workers import _base_budget

        begun, charged = False, 0
        try:
            poll_native_budget(budget, self)
            begun = True
            self.native_entries += 1
            status = begin()
            if status == -2:
                raise MemoryError("native model allocation failed")
            if status:
                raise ValueError("native model import refused")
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
                    if info["status"] in (3, 4):
                        reason = int(
                            self.lib.ecm_curve_family_models_reason(
                                self.context
                            )
                        )
                        if not 0 < reason < len(REASONS):
                            raise ArithmeticError(
                                "invalid native model reason"
                            )
                        divisor = (
                            self._model_export(10, n)
                            if info["status"] == 3
                            else n
                        )
                        if not 1 < divisor <= n or n % divisor:
                            raise ArithmeticError(
                                "invalid native model nonunit"
                            )
                        raise _NonunitError(divisor, REASONS[reason])
                    if info["status"] == 5:
                        raise InterruptedError("native model task cancelled")
                    if info["status"] == 7:
                        raise ValueError("uncertified Hessian scale")
                    if info["status"] != 2:
                        raise ArithmeticError("native model arithmetic failed")
                    return publish()
                status = self.lib.ecm_curve_family_step(
                    self.context, 5, actions
                )
                if status < 0 and status != -3:
                    raise ValueError("native model execution refused")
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

    def setup(self, n, index, model, budget):
        """Preserve the finite catalogue, signed point and named recovery."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native model owner is active")
        try:
            self._validate(n)
            rows = (
                catalogue.EDWARDS
                if model == "edwards"
                else catalogue.HESSIAN
                if model == "hessian"
                else ()
            )
            if type(index) is not int or not 0 <= index < len(rows):
                raise ValueError("JKL catalogue exhausted")
            values = rows[index][2:]
            if len(values) != 5 or any(
                type(value) is not int or value.bit_length() > 1024
                for value in values
            ):
                raise ValueError("invalid signed JKL catalogue coordinates")
            if not n % 2:
                budget.consume(64)
                _units(
                    (
                        (6, "characteristic"),
                        (SINGULAR[model][index], "discriminant"),
                    ),
                    n,
                    budget,
                )
                raise ArithmeticError("even characteristic guard failed")
            self._ensure_loaded(n, budget)
            self._store((n, *(abs(v) for v in values)))
            negatives = sum(
                (1 << i) for i, value in enumerate(values) if value < 0
            )

            def publish():
                count = 3 if model == "hessian" else 4
                return (
                    tuple(self._model_export(i, n) for i in range(count)),
                    self._model_export(4, n),
                    self._model_export(5, n),
                )

            return self._run_model(
                n,
                budget,
                lambda: self.lib.ecm_curve_family_models_setup_begin(
                    self.context,
                    self._values[0],
                    self._values + 1,
                    negatives,
                    int(model == "hessian"),
                ),
                publish,
            )
        finally:
            self._lock.release()

    def montgomery(self, point, a, d, n, budget, parameter=0):
        """Check the general-a full Montgomery twist with its actual point."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native model owner is active")
        try:
            if type(point) is not tuple or len(point) != 4:
                raise ValueError("invalid full Edwards map point")
            self._validate(n, point[:3], (a, d))
            if not n % 2 or type(parameter) is not int or parameter < 0:
                raise ValueError("invalid full Edwards map metadata")
            self._ensure_loaded(n, budget)
            self._store((n, a, d, *point[:3]))

            def publish():
                a24, b, u, v = (self._model_export(i, n) for i in range(6, 10))
                return CurvePackage(
                    n,
                    parameter,
                    0,
                    a24,
                    b,
                    (u, v),
                    (u, 1),
                    digest([catalogue.VERSION, n, a24, u]),
                )

            return self._run_model(
                n,
                budget,
                lambda: self.lib.ecm_curve_family_models_montgomery_begin(
                    self.context,
                    self._values[0],
                    self._values[1],
                    self._values[2],
                    self._values + 3,
                ),
                publish,
            )
        finally:
            self._lock.release()

    def cubic_image(self, point, row, n, budget):
        """Prove the rational Hessian image with its distinct alpha/beta."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native model owner is active")
        try:
            self._validate(n, point)
            if (
                len(point) != 3
                or not n % 2
                or type(row) is not tuple
                or len(row) != 7
                or any(type(v) is not int for v in row)
                or not all(0 < v < 2**64 for v in row[:3])
            ):
                raise ValueError("invalid Hessian image metadata")
            self._ensure_loaded(n, budget)
            self._store((n, *row[:3], *point))
            return self._run_model(
                n,
                budget,
                lambda: self.lib.ecm_curve_family_models_cubic_begin(
                    self.context,
                    *self._values[0:4],
                    self._values + 4,
                ),
                lambda: CubicImage(
                    (self._model_export(8, n), 1),
                    self._model_export(6, n),
                    self._model_export(7, n),
                ),
            )
        finally:
            self._lock.release()
