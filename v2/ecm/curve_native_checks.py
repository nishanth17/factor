"""Native chart, handoff, inverse and retained duplicate search checks."""

from .curve_families import _NonunitError
from .curve_handoff import Handoff
from .curve_native import NativeFullPoints
from .native_packet import _bytes
from .native_resources import poll_native_budget


class NativeCurveChecks(NativeFullPoints):
    """Bounded native checks with Python-owned canonical history mirrors."""

    identity = "f2-c-gmp-search-checks-v1"

    def _ensure_loaded(self, n, budget):
        super()._ensure_loaded(n, budget)
        if (
            self.packet.manifest.get("curve_family_checks_abi") != 2
            or self.lib.ecm_curve_family_checks_abi() != 2
        ):
            raise ValueError("native CURVE_FAMILY checks ABI mismatch")
        if not hasattr(self, "_incurred"):
            self._incurred = self.ffi.new("unsigned long long *")
            self._buffers.append(self._incurred)

    def _checks_get(self, field):
        return self.lib.ecm_curve_family_checks_get(
            self.context, field, self._atom
        )

    def _field(self, field, n):
        return self._export(field, n, getter=self._checks_get)

    def _call(self, n, point, coefficient, operation, budget, publish):
        from ..execution.ecm_workers import _base_budget

        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native checks owner is active")
        try:
            if self.closed:
                raise RuntimeError("native checks owner is closed")
            if (
                type(n) is not int
                or not 3 <= n < 2**1024
                or not n % 2
                or type(point) is not tuple
                or len(point) != 2
                or any(
                    type(v) is not int or not 0 <= v < n
                    for v in (*point, coefficient)
                )
            ):
                raise ValueError("invalid canonical native check input")
            self._ensure_loaded(n, budget)
            for index, value in enumerate((n, *point, coefficient)):
                raw = _bytes(value)
                self.ffi.memmove(self._values[index].data, raw, len(raw))
                self._values[index].size = len(raw)
            poll_native_budget(budget, self)
            self._incurred[0] = 0
            try:
                self.native_entries += 1
                status = self.lib.ecm_curve_family_checks_run(
                    self.context,
                    self._values,
                    operation,
                    self._incurred,
                )
            finally:
                _base_budget(budget).record_incurred_work(
                    int(self._incurred[0])
                )
            try:
                if status == -2:
                    raise MemoryError("native check allocation failed")
                if status < 0:
                    raise ValueError("native check import/history refused")
                return publish(status)
            finally:
                poll_native_budget(budget, self)
        finally:
            self._lock.release()

    def chart(self, point, n, budget, *, edwards=False):
        """Preserve chart proper-factor order and global-X-zero behavior."""
        if type(edwards) is not bool:
            raise TypeError("Edwards chart flag must be boolean")
        if edwards:
            if type(point) is not tuple or len(point) != 4:
                raise ValueError("invalid full Edwards chart input")
            point = point[1:3]

        def publish(status):
            if status == 1:
                return None, self._factor(n)
            if status == 2:
                return None, None
            if status:
                raise ArithmeticError("invalid native chart result")
            return tuple(self._field(i, n) for i in range(2)), None

        return self._call(n, point, 0, int(edwards), budget, publish)

    def _factor(self, n):
        factor = self._field(2, n)
        if not 1 < factor < n or n % factor:
            raise ArithmeticError("invalid native check factor")
        return factor

    def inverse(self, value, n, budget):
        """Keep the original named inverse-denominator recovery."""

        def publish(status):
            if status in (1, 2):
                raise _NonunitError(
                    self._factor(n) if status == 1 else n,
                    "inverse denominator",
                )
            if status:
                raise ArithmeticError("invalid native inverse result")
            return self._field(3, n)

        return self._call(n, (value, 0), 0, 3, budget, publish)

    def handoff(
        self, n, a24, point, search_identity, budget, *, trusted=False
    ):
        """Check actual Montgomery state without normalization or setup."""
        if (
            type(trusted) is not bool
            or type(search_identity) is not str
            or len(search_identity) != 64
            or any(c not in "0123456789abcdef" for c in search_identity)
        ):
            raise ValueError("missing exact search identity")

        def publish(status):
            if status == 5:
                raise ValueError("singular Montgomery handoff")
            if status not in (0, 1, 2, 3):
                raise ArithmeticError("invalid native handoff result")
            name = ("ready", "factor", "saturated", "low_order")[status]
            return Handoff(
                name,
                n,
                a24,
                point if status == 0 else None,
                search_identity,
                self._factor(n) if status == 1 else None,
            )

        return self._call(n, point, a24, 5 if trusted else 2, budget, publish)

    def duplicate(self, n, a24, point, budget, *, seen=None):
        """Compare/retain x-only state and commit its optional durable mirror.

        Commit the canonical mirror before a stoppable output: a native
        insertion that incurred work must survive cancellation and resume.
        """
        if seen is not None and type(seen) is not dict:
            raise TypeError("canonical duplicate history must be a dict")

        def publish(status):
            if status not in (0, 4):
                raise ArithmeticError("invalid native duplicate result")
            duplicate = status == 4
            if not duplicate and seen is not None:
                seen.setdefault(a24, []).append(point)
            return duplicate

        return self._call(n, point, a24, 4, budget, publish)
