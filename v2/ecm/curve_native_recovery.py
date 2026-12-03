"""Independent native short-Weierstrass recovery for Hessian actions."""

from .curve_families import PARAMETER_CAPACITY, _NonunitError
from .curve_jkl import HESSIAN
from .curve_native import NativeFullPoints
from .native_packet import _bytes
from .native_resources import native_bulk_allowed, poll_native_budget

REASONS = (
    "",
    "auxiliary doubling Y",
    "auxiliary saturated X",
    "auxiliary step H",
    "auxiliary step R",
    "JKL parameter",
    "JKL mu",
    "Hessian recovery chart",
    "Hessian to cubic",
    "cubic recovery scale",
    "cubic to Hessian",
    "characteristic",
    "formula coordinate",
    "formula scale",
)


class NativeHessianRecovery(NativeFullPoints):
    """Retain recovery GMP state without borrowing an auxiliary stream."""

    identity = "f2-c-gmp-hessian-recovery-v1"

    def _ensure_loaded(self, n, budget):
        super()._ensure_loaded(n, budget)
        if (
            self.packet.manifest.get("curve_family_recovery_abi") != 1
            or self.lib.ecm_curve_family_recovery_abi() != 1
        ):
            raise ValueError("native Hessian recovery ABI mismatch")

    def _recovery_get(self, field):
        return self.lib.ecm_curve_family_recovery_get(
            self.context, field, self._atom
        )

    def _recovery_export(self, field, n):
        return self._export(field, n, getter=self._recovery_get)

    def replay(self, point, scalar, n, budget, row=HESSIAN[0]):
        """Preserve the independent map, scalar action and recovery order.

        Canonical identity is a cheap pre-load exit. Every nontrivial numerical
        map, checked inverse and Jacobian scalar action executes natively.
        """
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native Hessian recovery is active")
        begun, charged = False, 0
        from ..execution.ecm_workers import _base_budget

        try:
            if self.closed:
                raise RuntimeError("native Hessian recovery is closed")
            if (
                type(n) is not int
                or not 3 <= n < 2**1024
                or not n % 2
                or type(point) is not tuple
                or len(point) != 3
                or any(type(v) is not int or not 0 <= v < n for v in point)
            ):
                raise ValueError("invalid canonical Hessian recovery point")
            if point[0] == 0 and (point[1] + point[2]) % n == 0:
                return 0, n - 1, 1
            if (
                type(row) is not tuple
                or len(row) != 7
                or any(type(v) is not int for v in row)
                or not all(0 <= row[i] < 2**64 for i in (0, 1, 2, 3))
            ):
                raise ValueError("invalid Hessian recovery catalogue row")
            # Invalid scalar refusal occurs after map checks, as in Python.
            native_scalar = (
                scalar
                if (type(scalar) is int and 1 <= scalar <= PARAMETER_CAPACITY)
                else 0
            )
            self._ensure_loaded(n, budget)
            for index, value in enumerate((n, row[0], row[1], row[3], *point)):
                raw = _bytes(value)
                self.ffi.memmove(self._values[index].data, raw, len(raw))
                self._values[index].size = len(raw)
            poll_native_budget(budget, self)
            begun = True
            self.native_entries += 1
            status = self.lib.ecm_curve_family_recovery_begin(
                self.context,
                *self._values[0:4],
                self._values + 4,
                native_scalar,
                row[2],
            )
            if status == -2:
                raise MemoryError("native Hessian recovery allocation failed")
            if status:
                raise ValueError("native Hessian recovery input refused")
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
                    break
                status = self.lib.ecm_curve_family_step(
                    self.context, 5, actions
                )
                if status < 0 and status != -3:
                    raise ValueError(
                        "native Hessian recovery execution refused"
                    )
            if info["status"] in (3, 4):
                reason = int(
                    self.lib.ecm_curve_family_recovery_reason(self.context)
                )
                if not 0 < reason < len(REASONS):
                    raise ArithmeticError("invalid Hessian recovery reason")
                divisor = (
                    self._recovery_export(3, n) if info["status"] == 3 else n
                )
                if not 1 < divisor <= n or n % divisor:
                    raise ArithmeticError("invalid Hessian recovery divisor")
                raise _NonunitError(divisor, REASONS[reason])
            if info["status"] == 5:
                raise InterruptedError("native Hessian recovery cancelled")
            if info["status"] == 7:
                raise ValueError("uncertified Hessian catalogue scale")
            if info["status"] == 8:
                raise ValueError(
                    "auxiliary scalar exceeds the finite parameter stream"
                )
            if info["status"] != 2:
                raise ArithmeticError("invalid native Hessian recovery image")
            return tuple(self._recovery_export(i, n) for i in range(3))
        finally:
            try:
                if begun:
                    try:
                        info = self._read()
                        _base_budget(budget).record_incurred_work(
                            info["work"] - charged
                        )
                        self.last_info = info
                    finally:
                        self.lib.ecm_curve_family_abort(self.context)
            finally:
                self._lock.release()
