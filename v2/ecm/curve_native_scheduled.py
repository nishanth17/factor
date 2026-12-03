"""Checked streaming certificates for the existing v4 Edwards schedules."""

from dataclasses import dataclass

from .curve_native import PROGRAM_CACHE_BYTES, NativeFullPoints
from .curve_optimized_kernels import KernelResult
from .curve_optimized_plans import MAX_SCALAR_BITS, Plan, runs
from .native_packet import _bytes
from .native_resources import native_bulk_allowed, poll_native_budget

VERSION = "f2-native-v4-scheduled-v1"


@dataclass(frozen=True)
class ScheduledProgram:
    scalar: int
    maximum_digit: int
    operations: bytes
    actions: int
    mixed: bool
    sparse: bool


def verify(program):
    """Reconstruct exact scalars in bounded word-size Horner blocks."""
    if (
        type(program) is not ScheduledProgram
        or type(program.scalar) is not int
        or not 0 < program.scalar < 1 << MAX_SCALAR_BITS
        or type(program.maximum_digit) is not int
        or not 1 <= program.maximum_digit <= 63
        or not program.maximum_digit % 2
        or type(program.operations) is not bytes
        or type(program.actions) is not int
        or not 1 <= program.actions <= 3 * (MAX_SCALAR_BITS + 1)
        or type(program.mixed) is not bool
        or type(program.sparse) is not bool
    ):
        raise ValueError("invalid scheduled scalar certificate")
    value = offset = 0
    multiplier = 1

    def action(base, digit):
        nonlocal value, multiplier, offset
        if multiplier * base > 1 << 56:
            value = value * multiplier + offset
            if value <= 0 or value.bit_length() > MAX_SCALAR_BITS + 6:
                raise ValueError("invalid scheduled scalar intermediate")
            multiplier, offset = 1, 0
        multiplier *= base
        offset = base * offset + digit

    if program.mixed:
        if (
            program.sparse
            or program.maximum_digit != 1
            or not program.operations
            or len(program.operations) > 2 * MAX_SCALAR_BITS + 1
            or program.operations[0] != 4
        ):
            raise ValueError("invalid mixed scheduled structure")
        counted = 0
        previous = None
        for operation in program.operations:
            if operation in (2, 3):
                action(operation, 0)
            elif operation in (4, 5):
                if previous is not None and previous not in (2, 3):
                    raise ValueError("adjacent mixed corrections")
                action(1, 1 if operation == 4 else -1)
            else:
                raise ValueError("invalid mixed scheduled operation")
            counted += 3 if operation == 3 else 1
            previous = operation
    else:
        if (
            not program.operations
            or len(program.operations) > 3 * (MAX_SCALAR_BITS + 1)
            or (program.sparse and len(program.operations) % 3)
        ):
            raise ValueError("invalid binary scheduled structure")
        bits = additions = 0
        small = 0
        for run, encoded in runs(program):
            digit = encoded - 64
            if (
                not 1 <= run <= 65535
                or abs(digit) > program.maximum_digit
                or (digit and not digit % 2)
                or (not bits and (run != 1 or digit <= 0))
            ):
                raise ValueError("invalid scheduled digit/run")
            bits += run
            additions += bool(digit)
            if bits > MAX_SCALAR_BITS + 1:
                raise ValueError("scheduled binary expansion is too long")
            for index in range(run):
                current = digit if index == run - 1 else 0
                if small <= program.maximum_digit:
                    small = 2 * small + current
                    if small <= 0:
                        raise ValueError("nonpositive scheduled prefix")
                action(2, current)
        counted = bits + additions
    value = value * multiplier + offset
    if counted != program.actions or value != program.scalar:
        raise ValueError("scheduled scalar/action proof disagrees")
    return True


def compile_scheduled(plan):
    """Preserve the trusted v4 recoding without expanding an SSA graph."""
    if type(plan) is not Plan:
        raise TypeError("native scheduled execution requires a v4 Plan")
    program = ScheduledProgram(
        plan.scalar,
        plan.maximum_digit,
        plan.operations,
        plan.actions,
        plan.mixed,
        plan.sparse,
    )
    verify(program)
    return program


class NativeScheduledPoints(NativeFullPoints):
    """Resident v4 Edwards schedules, including whole-stage scalar plans."""

    identity = VERSION

    def _ensure_loaded(self, n, budget):
        super()._ensure_loaded(n, budget)
        if (
            self.packet.manifest.get("curve_family_schedule_abi") != 1
            or self.lib.ecm_curve_family_scheduled_abi() != 1
        ):
            raise ValueError("native CURVE_FAMILY scheduled ABI mismatch")

    def _destroy_program(self, pointer):
        return self.lib.ecm_curve_family_schedule_destroy(pointer)

    def _get(self, field):
        return self.lib.ecm_curve_family_scheduled_get(
            self.context, field, self._atom
        )

    def _register_scheduled(self, program, budget):
        if program in self._programs:
            self.cache_hits += 1
            self._programs.move_to_end(program)
            return self._programs[program][0], False
        verify(program)
        raw_scalar = _bytes(program.scalar)
        size = len(raw_scalar) + len(program.operations) + 512
        budget.consume(size)
        ffi, lib = self.ffi, self.lib
        owners = []
        try:
            scalar = ffi.new("unsigned char[]", raw_scalar)
            owners.append(scalar)
            value = ffi.new("ecm_value *")
            owners.append(value)
            value.data, value.size = scalar, len(raw_scalar)
            code = ffi.new("unsigned char[]", program.operations)
            owners.append(code)
            output = ffi.new("ecm_curve_family_schedule **")
            owners.append(output)
            status = lib.ecm_curve_family_schedule_create(
                output,
                value[0],
                code,
                len(program.operations),
                program.maximum_digit,
                int(program.mixed),
                int(program.sparse),
                program.actions,
            )
            if status:
                if status == -2:
                    raise MemoryError("native scheduled allocation failed")
                raise ValueError("native scheduled scalar proof refused")
            pointer = output[0]
        finally:
            for owner in reversed(owners):
                ffi.release(owner)
        try:
            self.registrations += 1
            # Oversized valid certificates execute with transient ownership;
            # the retention capacity must never refuse numerical work.
            if size > PROGRAM_CACHE_BYTES:
                return pointer, True
            while (
                self._programs
                and self._cache_bytes + size > PROGRAM_CACHE_BYTES
            ):
                _, (prior, charged) = self._programs.popitem(last=False)
                if self._destroy_program(prior):
                    raise RuntimeError("idle scheduled program is borrowed")
                self._cache_bytes -= charged
            self._programs[program] = pointer, size
            self._cache_bytes += size
            return pointer, False
        except BaseException:
            self._destroy_program(pointer)
            raise

    def multiply(self, program, point, d, n, config, budget, *, final=False):
        """Preserve v4's exact schedule, flags, scales and recovery order."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native scheduled owner is active")
        begun = False
        charged = 0
        pointer = None
        transient = False
        try:
            if type(program) is not ScheduledProgram:
                raise TypeError("native v4 execution requires its certificate")
            if (
                config.stage_one_model != "edwards"
                or type(final) is not bool
                or type(n) is not int
                or n < 3
                or not n % 2
                or n.bit_length() > 1024
                or type(d) is not int
                or type(point) is not tuple
                or len(point) != 4
                or any(
                    type(value) is not int or not 0 <= value < n
                    for value in point
                )
            ):
                raise ValueError("invalid native scheduled curve input")
            if program.mixed != (config.scalar_strategy == "mixed23") or (
                not program.mixed and program.sparse != config.sparse_digits
            ):
                raise ValueError("native scheduled recoding/config mismatch")
            self._ensure_loaded(n, budget)
            poll_native_budget(budget, self)
            pointer, transient = self._register_scheduled(program, budget)
            for index, value in enumerate((n, d % n, *point)):
                raw = _bytes(value)
                self.ffi.memmove(self._values[index].data, raw, len(raw))
                self._values[index].size = len(raw)
            names = (
                "seed_leading",
                "table_readdition",
                "normalized_table",
                "pooled_gcd",
                "trusted_points",
                "direct_handoff",
                "coefficient_free",
                "tripling",
                "reuse_chart_gcd",
                "inverse_first",
            )
            if any(type(getattr(config, name)) is not bool for name in names):
                raise ValueError("native scheduled flags must be boolean")
            flags = sum(
                (1 << index) * int(getattr(config, name))
                for index, name in enumerate(names)
                if name != "direct_handoff" or final
            )
            begun = True
            self.native_entries += 1
            status = self.lib.ecm_curve_family_scheduled_begin(
                self.context,
                pointer,
                self._values[0],
                self._values[1],
                self._values + 2,
                flags,
            )
            if status:
                raise ValueError("native scheduled input refused")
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
                    raise ValueError("native scheduled execution refused")
            if info["status"] == 3:
                factor = self._export(4, n)
                if not 1 < factor < n or n % factor:
                    raise ArithmeticError("invalid native scheduled factor")
                return KernelResult(factor=factor, exceptional=True)
            if info["status"] == 4:
                return KernelResult(exceptional=True)
            if info["status"] == 5:
                raise InterruptedError("native scheduled execution cancelled")
            if info["status"] != 2:
                raise ArithmeticError("native scheduled membership failed")
            direct = final and config.direct_handoff
            return KernelResult(
                point=None
                if direct
                else tuple(self._export(index, n) for index in range(4)),
                mapped=tuple(self._export(index, n) for index in (5, 6)),
            )
        finally:
            try:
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
                    if transient and pointer is not None:
                        if self._destroy_program(pointer):
                            raise RuntimeError(
                                "transient schedule is borrowed"
                            )
            finally:
                self._lock.release()
