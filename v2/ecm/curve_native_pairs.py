"""Explicit resident paired/wheel continuation of an actual curve-package
curve state.
"""

from struct import pack

from .curve_native import PROGRAM_CACHE_BYTES, NativeFullPoints
from .curve_native_pairs_programs import compile_pairs, verify_program
from .native_packet import _bytes
from .native_resources import native_bulk_allowed, poll_native_budget
from .programs import CoverageBlock, ProgramBlock

PHASES = (
    "stage_two_setup",
    "pair_baby",
    "pair_terms",
    "pair_term_replay",
    "pair_scalar_replay",
)


class NativePairedContinuation(NativeFullPoints):
    """Retain points/tables and verified bounded plans across native slices.

    Python supplies private-sieve metadata and supervision. Only a terminal
    factor is exported in production; optional diagnostics export terminal
    tables for independent arithmetic checks. There is no stage-one replay.
    """

    identity = "f2-c-gmp-paired-continuation-v1"

    def __init__(self, **options):
        super().__init__(**options)
        self.last_phase = None
        self.last_diagnostics = None
        self.program_refills = 0
        self.unretained = 0

    def _ensure_loaded(self, n, budget):
        super()._ensure_loaded(n, budget)
        if (
            self.packet.manifest.get("curve_family_pairs_abi") != 1
            or self.lib.ecm_curve_family_pairs_abi() != 1
        ):
            raise ValueError("native paired ABI mismatch")

    def _destroy_program(self, pointer):
        return self.lib.ecm_curve_family_pair_program_destroy(pointer)

    def _register(self, program, budget):
        if program in self._programs:
            self.cache_hits += 1
            self._programs.move_to_end(program)
            return self._programs[program][0], True
        verify_program(program, budget)
        size = 512 + len(program.primes) + len(program.records)
        budget.consume(size)
        owners = []
        ffi, lib = self.ffi, self.lib
        try:
            output = ffi.new("ecm_curve_family_pair_program **")
            owners.append(output)
            primes = ffi.new("unsigned char[]", program.primes)
            owners.append(primes)
            records = ffi.new("unsigned char[]", program.records)
            owners.append(records)
            status = lib.ecm_curve_family_pair_program_create(
                output,
                program.b1,
                program.b2,
                program.lo,
                program.hi,
                program.distance,
                program.wheel,
                primes,
                len(program.primes),
                records,
                len(program.records),
            )
            if status == -2:
                raise MemoryError("native paired program allocation failed")
            if status:
                raise ValueError("native paired coverage proof refused")
            pointer = output[0]
        finally:
            for value in reversed(owners):
                ffi.release(value)
        self.registrations += 1
        if size > PROGRAM_CACHE_BYTES:
            self.unretained += 1
            return pointer, False
        try:
            while (
                self._programs
                and self._cache_bytes + size > PROGRAM_CACHE_BYTES
            ):
                _, (prior, charged) = self._programs.popitem(last=False)
                if self._destroy_program(prior):
                    raise RuntimeError("native paired program is borrowed")
                self._cache_bytes -= charged
            self._programs[program] = pointer, size
        except BaseException:
            self._destroy_program(pointer)
            raise
        self._cache_bytes += size
        return pointer, True

    def _plan(self, b1, b2, distance, wheel, context, budget):
        lo = int(self.lib.ecm_curve_family_pairs_stat(self.context, 1))
        hi = min(b2 + 1, lo + 2 * context.segment_size)
        if wheel and hi < b2 + 1:
            hi -= (hi - wheel // 2) % wheel
        if hi <= lo:
            raise ValueError("native wheel cell exceeds its prime block")
        values = context.program_segment(lo, hi, budget)
        block = ProgramBlock(
            lo, hi, None, b"".join(pack("<Q", prime) for prime in values), b""
        )
        cursor = dict(left=lo, next=hi, values=values)
        records = context.coverage(
            cursor,
            b1=b1,
            b2=b2,
            distance=distance,
            budget=budget,
            wheel=wheel or None,
        )
        budget.consume(len(values) + len(records))
        coverage = CoverageBlock(
            lo,
            hi,
            b1,
            b2,
            distance,
            b"".join(pack("<QQQQ", *record) for record in records),
        )
        return compile_pairs(
            coverage, block, wheel=wheel or None, budget=budget
        )

    def _field(self, field, n, index=0):
        return self._export(
            field,
            n,
            getter=lambda selected: self.lib.ecm_curve_family_pairs_get(
                self.context, selected, index, self._atom
            ),
        )

    def _diagnostics(self, n):
        def stat(field):
            return int(
                self.lib.ecm_curve_family_pairs_stat(self.context, field)
            )

        distance = self._distance
        start = 0 if self._wheel else 1
        return dict(
            center=stat(2),
            next=stat(1),
            recovery=stat(5),
            recovery_side=stat(6),
            product=self._field(9, n),
            terms=[self._field(10, n, i) for i in range(stat(4))],
            baby=(
                ([] if self._wheel else [None])
                + [
                    tuple(self._field(f, n, i) for f in (11, 12))
                    for i in range(start, stat(3))
                ]
                if distance
                else []
            ),
            pair_step=tuple(self._field(f, n) for f in (3, 4))
            if distance
            else None,
            giant=tuple(self._field(f, n) for f in (5, 6))
            if distance
            else None,
            previous=tuple(self._field(f, n) for f in (7, 8))
            if distance
            else None,
        )

    def run(
        self,
        n,
        point,
        a24,
        b1,
        b2,
        budget,
        context,
        config,
        *,
        family,
        diagnostics=False,
    ):
        """Return a terminal outcome for canonical Montgomery-image state."""
        from ..execution.ecm_workers import _base_budget

        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native paired owner is active")
        begun, charged, temporary = False, 0, None
        self.last_phase = self.last_diagnostics = None
        try:
            wheel = config.ecm_pair_wheel or 0
            distance = wheel // 2 if wheel else config.ecm_pair_distance
            if (
                type(n) is not int
                or not 3 <= n < 2**1024
                or not n % 2
                or type(point) is not tuple
                or len(point) != 2
                or any(
                    type(v) is not int or not 0 <= v < n for v in (*point, a24)
                )
                or any(type(v) is not int for v in (b1, b2, distance, wheel))
                or not 2 <= b1 <= b2 < 2**32
                or not 0 <= distance <= 131072
                or not 0 <= wheel <= 65536
                or not 1 <= config.gcd_batch <= 65536
                or not 1 <= context.segment_size <= 32768
                or not isinstance(family, str)
                or not family
                or type(diagnostics) is not bool
            ):
                raise ValueError("invalid native paired import")
            self._ensure_loaded(n, budget)
            for index, value in enumerate((n, *point, a24)):
                raw = _bytes(value)
                self.ffi.memmove(self._values[index].data, raw, len(raw))
                self._values[index].size = len(raw)
            self._distance, self._wheel = distance, wheel
            poll_native_budget(budget, self)
            begun = True
            self.native_entries += 1
            status = self.lib.ecm_curve_family_pairs_begin(
                self.context,
                self._values,
                b1,
                b2,
                distance,
                wheel,
                config.gcd_batch,
            )
            if status == -2:
                raise MemoryError("native paired state allocation failed")
            if status:
                raise ValueError("native paired curve import refused")
            actions = 32 if native_bulk_allowed(budget) else 1
            while True:
                info = self._read()
                _base_budget(budget).record_incurred_work(
                    info["work"] - charged
                )
                charged = info["work"]
                self.last_info = info
                self.last_phase = PHASES[
                    int(self.lib.ecm_curve_family_pairs_stat(self.context, 0))
                ]
                poll_native_budget(budget, self)
                if info["status"] == 9:
                    # The previous block has released its borrower, including
                    # empty blocks. Never skip a gap or retain a B2-sized plan.
                    if temporary is not None:
                        if self._destroy_program(temporary):
                            raise RuntimeError(
                                "unretained paired program is borrowed"
                            )
                        temporary = None
                    program = self._plan(
                        b1, b2, distance, wheel, context, budget
                    )
                    pointer, retained = self._register(program, budget)
                    if not retained:
                        temporary = pointer
                    if self.lib.ecm_curve_family_pairs_feed(
                        self.context, pointer
                    ):
                        raise ValueError(
                            "native paired contiguous program refused"
                        )
                    self.program_refills += 1
                elif info["status"] == 1:
                    status = self.lib.ecm_curve_family_step(
                        self.context, 5, actions
                    )
                    if status < 0 and status != -3:
                        raise ValueError("native paired execution refused")
                else:
                    break
            if info["status"] == 5:
                raise InterruptedError("native paired execution cancelled")
            if info["status"] not in (2, 3):
                raise ArithmeticError("native paired arithmetic failed")
            factor = self._field(0, n) if info["status"] == 3 else None
            if factor is not None and (not 1 < factor < n or n % factor):
                raise ArithmeticError("invalid native paired factor")
            if diagnostics:
                budget.consume(
                    2
                    * int(
                        self.lib.ecm_curve_family_pairs_stat(self.context, 3)
                    )
                    + 32
                )
                self.last_diagnostics = self._diagnostics(n)
            poll_native_budget(budget, self)
            return dict(done=True, factor=factor, phase=self.last_phase)
        finally:
            try:
                if begun:
                    try:
                        info = self._read()
                        _base_budget(budget).record_incurred_work(
                            info["work"] - charged
                        )
                        self.last_info = info
                        self.last_phase = PHASES[
                            int(
                                self.lib.ecm_curve_family_pairs_stat(
                                    self.context, 0
                                )
                            )
                        ]
                    finally:
                        self.lib.ecm_curve_family_abort(self.context)
            finally:
                try:
                    if temporary is not None and self._destroy_program(
                        temporary
                    ):
                        raise RuntimeError("unretained program survived abort")
                finally:
                    self._lock.release()
