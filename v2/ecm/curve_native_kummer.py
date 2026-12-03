"""Native quotient/Cd construction, full maps and exact binary ladders."""

from .curve_families import (
    MAX_INPUT_BITS,
    PARAMETER_CAPACITY,
    CurvePackage,
    SetupOutcome,
    _NonunitError,
    digest,
)
from .curve_native_scheduled import (
    NativeScheduledPoints,
    ScheduledProgram,
    verify,
)
from .curve_optimized_kernels import KernelResult
from .curve_optimized_plans import Plan
from .native_packet import _bytes
from .native_resources import native_bulk_allowed, poll_native_budget

REASONS = (
    "",
    "inverse denominator",
    "batch denominator",
    "Cd characteristic",
    "Cd d",
    "Cd discriminant",
    "quotient A-2",
    "quotient A+2",
)


def compile_kummer(plan):
    """Bind the existing binary plan to the shared immutable scalar proof."""
    if (
        type(plan) is not Plan
        or plan.maximum_digit != 1
        or plan.mixed
        or plan.sparse
        or type(plan.operations) is not bytes
        or any(bit > 1 for bit in plan.operations)
        or plan.actions != 2 * len(plan.operations) + 1
    ):
        raise ValueError("invalid native Kummer binary plan")
    code = b"A" + bytes(64 + bit for bit in plan.operations)
    result = ScheduledProgram(
        plan.scalar,
        1,
        code,
        len(code) + sum(value != 64 for value in code),
        False,
        False,
    )
    verify(result)
    return result


def verify_binary(program):
    if (
        type(program) is not ScheduledProgram
        or program.maximum_digit != 1
        or program.mixed
        or program.sparse
        or not program.operations
        or program.operations[0] != 65
        or any(value not in (64, 65) for value in program.operations)
    ):
        raise ValueError("native Kummer program is not binary")
    verify(program)
    return True


class NativeKummerPoints(NativeScheduledPoints):
    """Resident current Kummer variants, sharing verified program retention."""

    identity = "f2-c-gmp-kummer-v1"

    def _ensure_loaded(self, n, budget):
        super()._ensure_loaded(n, budget)
        if (
            self.packet.manifest.get("curve_family_kummer_abi") != 1
            or self.lib.ecm_curve_family_kummer_abi() != 1
        ):
            raise ValueError("native CURVE_FAMILY Kummer ABI mismatch")

    def _get(self, field):
        return self.lib.ecm_curve_family_kummer_get(
            self.context, field, self._atom
        )

    def _put(self, values):
        for index, value in enumerate(values):
            raw = _bytes(value)
            self.ffi.memmove(self._values[index].data, raw, len(raw))
            self._values[index].size = len(raw)

    @staticmethod
    def _validate(n, point=(), coefficients=()):
        if (
            type(n) is not int
            or not 3 <= n < 2**1024
            or type(point) is not tuple
            or any(
                type(v) is not int or not 0 <= v < n
                for v in (*point, *coefficients)
            )
        ):
            raise ValueError("invalid canonical Kummer input")

    def _run(self, budget, begin, publish):
        """Run one loaded task; settle work before stoppable publication."""
        from ..execution.ecm_workers import _base_budget

        begun, charged = False, 0
        try:
            poll_native_budget(budget, self)
            begun = True
            self.native_entries += 1
            status = begin()
            if status == -2:
                raise MemoryError("native Kummer allocation failed")
            if status:
                raise ValueError("native Kummer state/program refused")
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
                    if info["status"] == 5:
                        raise InterruptedError(
                            "native Kummer execution cancelled"
                        )
                    if info["status"] == 7:
                        raise ValueError("missing certified quotient root")
                    if info["status"] not in (2, 3, 4):
                        raise ArithmeticError(
                            "native Kummer arithmetic failed"
                        )
                    return publish(info)
                status = self.lib.ecm_curve_family_step(
                    self.context, 5, actions
                )
                if status < 0 and status != -3:
                    raise ValueError("native Kummer execution refused")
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

    def _factor(self, n):
        factor = self._export(4, n)
        if not 1 < factor < n or n % factor:
            raise ArithmeticError("invalid native Kummer factor")
        return factor

    def multiply(
        self, program, point, coefficient, n, config, budget, *, root=None
    ):
        """Execute current binary variants; root is an explicit experiment.

        A supplied root is certified natively against coefficient*(1-root²)=1.
        It does not make a root-producing curve family or config available.
        """
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native Kummer owner is active")
        pointer, transient = None, False
        try:
            verify_binary(program)
            self._validate(n, point, (coefficient,))
            if (
                len(point) != 2
                or not n % 2
                or config.stage_one_model not in ("quotient", "cd")
                or (
                    root is not None
                    and (
                        config.stage_one_model != "quotient"
                        or type(root) is not int
                        or not 0 <= root < n
                    )
                )
            ):
                raise ValueError("invalid native Kummer model/root")
            self._ensure_loaded(n, budget)
            pointer, transient = self._register_scheduled(program, budget)
            self._put((n, coefficient, *point, 0 if root is None else root))
            flags = (
                int(config.stage_one_model == "cd")
                | (
                    2
                    * (
                        config.differential_formula == "squares"
                        and root is None
                    )
                )
                | (4 * config.normalize_difference)
                | (8 * config.inverse_first)
                | (16 * config.native_first_double)
                | (32 * (root is not None))
            )

            def publish(info):
                if info["status"] == 3:
                    return KernelResult(
                        factor=self._factor(n), exceptional=True
                    )
                if info["status"] == 4:
                    return KernelResult(exceptional=True)
                return KernelResult(
                    point=tuple(self._export(i, n) for i in range(2)),
                    mapped=tuple(self._export(i, n) for i in range(2, 4)),
                )

            return self._run(
                budget,
                lambda: self.lib.ecm_curve_family_kummer_begin(
                    self.context, pointer, *self._values[0:5], flags
                ),
                publish,
            )
        finally:
            try:
                if transient and pointer is not None:
                    if self._destroy_program(pointer):
                        raise RuntimeError("native Kummer program is borrowed")
            finally:
                self._lock.release()

    def _nonunit(self, n, info):
        reason = int(self.lib.ecm_curve_family_kummer_reason(self.context))
        if not 0 < reason < len(REASONS):
            raise ArithmeticError("invalid native Kummer denominator reason")
        divisor = self._factor(n) if info["status"] == 3 else n
        return _NonunitError(divisor, REASONS[reason])

    def _package(self, n, parameter, sigma=None):
        a24, b, x, y, value, px, pz = (
            self._export(field, n) for field in range(5, 12)
        )
        return CurvePackage(
            n,
            parameter,
            value if sigma is None else sigma,
            a24,
            b,
            (x, y),
            (px, pz),
            digest([n, a24, b, x]),
        )

    def setup_cd(self, n, parameter, budget, *, inverse_first=True):
        """Return the existing exact direct-stream setup outcome."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native Kummer owner is active")
        try:
            if self.closed:
                raise RuntimeError("native Kummer owner is closed")
            self._validate(n)
            if (
                n.bit_length() > MAX_INPUT_BITS
                or type(parameter) is not int
                or not 1 <= parameter <= PARAMETER_CAPACITY
                or type(inverse_first) is not bool
            ):
                raise ValueError("invalid Cd setup parameter")
            if not n % 2:
                budget.consume(1)
                return SetupOutcome(
                    "factor", factor=2, reason="Cd characteristic"
                )
            self._ensure_loaded(n, budget)
            self._put((n,))

            def publish(info):
                if info["status"] in (3, 4):
                    error = self._nonunit(n, info)
                    return SetupOutcome(
                        "factor" if error.divisor < n else "retry",
                        factor=error.divisor if error.divisor < n else None,
                        reason=error.name,
                    )
                return SetupOutcome(
                    "usable", package=self._package(n, parameter)
                )

            return self._run(
                budget,
                lambda: self.lib.ecm_curve_family_cd_setup_begin(
                    self.context,
                    self._values[0],
                    parameter,
                    int(inverse_first),
                ),
                publish,
            )
        finally:
            self._lock.release()

    def quotient_package(
        self, package, point, d, budget, *, inverse_first=True
    ):
        """Checked full quotient map, retaining the actual input's metadata."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native Kummer owner is active")
        try:
            if type(package) is not CurvePackage:
                raise ValueError("expected a checked source package")
            n = package.n
            self._validate(n, point, (d,))
            if len(point) != 4 or not n % 2 or type(inverse_first) is not bool:
                raise ValueError("invalid full quotient map input")
            self._ensure_loaded(n, budget)
            self._put((n, d, *point))

            def publish(info):
                if info["status"] in (3, 4):
                    raise self._nonunit(n, info)
                return (
                    self._package(n, package.parameter, package.sigma),
                    tuple(self._export(i, n) for i in (13, 14)),
                    self._export(12, n),
                )

            return self._run(
                budget,
                lambda: self.lib.ecm_curve_family_quotient_map_begin(
                    self.context,
                    self._values[0],
                    self._values[1],
                    self._values + 2,
                    int(inverse_first),
                ),
                publish,
            )
        finally:
            self._lock.release()
