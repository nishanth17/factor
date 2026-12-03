"""Explicit resident ordinary-GMP execution of curve-package full-point
certificates.

Configuration and durable state remain Python-owned. This feature never
activates automatically and never substitutes an incumbent Suyama curve.
"""

from collections import OrderedDict
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from threading import Lock

from .curve_native_programs import FullProgram, verify_program
from .curve_optimized_kernels import KernelResult
from .native_packet import SOURCE, NativePacket, _bytes
from .native_resources import (
    close_resource_checks,
    native_bulk_allowed,
    poll_native_budget,
)

IDENTITY = "f2-c-gmp-full-point-v1"
PROGRAM_CACHE_BYTES = 1024**2


@lru_cache(maxsize=1)
def source_identity():
    digest = sha256(Path(__file__).read_bytes())
    for path in (
        SOURCE / "curve_family.c",
        SOURCE / "curve_family.h",
        SOURCE / "curve_family_scheduled.c",
        SOURCE / "curve_family_auxiliary.c",
        SOURCE / "curve_family_construction.c",
        SOURCE / "curve_family_differential.c",
        SOURCE / "curve_family_kummer.c",
        SOURCE / "curve_family_models.c",
        SOURCE / "curve_family_recovery.c",
        SOURCE / "curve_family_continuation.c",
        SOURCE / "curve_family_checks.c",
        SOURCE / "curve_family_pairs.c",
        SOURCE / "curve_family_sequence.c",
        Path(__file__).with_name("curve_native_sequence.py"),
        Path(__file__).with_name("curve_native_pairs.py"),
        Path(__file__).with_name("curve_native_pairs_programs.py"),
        Path(__file__).with_name("programs.py"),
        Path(__file__).with_name("paired.py"),
        Path(__file__).with_name("wheel.py"),
        Path(__file__).with_name("curve_native_checks.py"),
        Path(__file__).with_name("curve_native_search.py"),
        Path(__file__).with_name("curve_native_search_common.py"),
        Path(__file__).with_name("curve_native_optimized_search.py"),
        Path(__file__).with_name("curve_optimized_search.py"),
        Path(__file__).with_name("curve_chain_search.py"),
        Path(__file__).with_name("curve_search.py"),
        Path(__file__).with_name("curve_exact_chains.py"),
        Path(__file__).with_name("curve_chain_data.py"),
        Path(__file__).with_name("curve_differential.py"),
        Path(__file__).with_name("chain_records.py"),
        Path(__file__).with_name("prac.py"),
        Path(__file__).with_name("chain_data.py"),
        Path(__file__).with_name("cf_data.py"),
        Path(__file__).with_name("curve_families.py"),
        Path(__file__).with_name("curve_optimized_setup.py"),
        Path(__file__).with_name("curve_optimized_plans.py"),
        Path(__file__).with_name("curve_cubic_continuation.py"),
        Path(__file__).with_name("stage_two.py"),
        Path(__file__).parents[1] / "execution" / "stage_jobs.py",
        Path(__file__).parents[1] / "execution" / "portfolio_config.py",
        Path(__file__).with_name("curve_native_continuation.py"),
        Path(__file__).with_name("native_curve.py"),
        Path(__file__).with_name("curve_native_recovery.py"),
        Path(__file__).with_name("curve_native_models.py"),
        Path(__file__).with_name("curve_jkl.py"),
        Path(__file__).with_name("curve_native_kummer.py"),
        Path(__file__).with_name("curve_native_differential.py"),
        Path(__file__).with_name("curve_native_scheduled.py"),
        Path(__file__).with_name("curve_native_setup.py"),
        Path(__file__).with_name("curve_native_programs.py"),
        Path(__file__).with_name("native_packet.py"),
        SOURCE / "packet.c",
        SOURCE / "packet.h",
    ):
        digest.update(path.read_bytes())
    return IDENTITY + "/" + digest.hexdigest()


class NativeFullPoints:
    """One nonreentrant resident full-point owner and bounded program cache.

    Cache eviction changes preparation costs, never mathematical work or
    admission. Bytecode and scalar proofs are copied and verified in C once
    per retained program. Points, constants, guards and scratch remain native
    across cooperative slices. Canonical output is exported only at completion.
    """

    identity = IDENTITY

    def __init__(self, *, _binding=None, _cancel_after=0):
        self.packet = NativePacket(_feature="curve_family", _binding=_binding)
        self.ffi = self.lib = self.context = None
        self.closed = False
        self._lock = Lock()
        self._programs = OrderedDict()
        self._cache_bytes = 0
        self._buffers = []
        self._cancel_after = _cancel_after
        self.last_info = None
        self.native_entries = self.registrations = self.cache_hits = 0

    def _ensure_loaded(self, n, budget):
        if self.closed:
            raise RuntimeError("native CURVE_FAMILY owner is closed")
        if not self.packet.available(n, budget):
            raise RuntimeError("native CURVE_FAMILY feature was not admitted")
        if self.context is not None:
            return
        ffi, lib = self.packet.ffi, self.packet.lib
        if self.packet.manifest.get("features") != {"curve_family": 1}:
            raise ValueError("native CURVE_FAMILY build capability is missing")
        if lib.ecm_curve_family_abi() != 1:
            raise ValueError("native CURVE_FAMILY ABI mismatch")
        context = lib.ecm_curve_family_create(self.packet.context)
        if context == ffi.NULL:
            raise MemoryError("native CURVE_FAMILY scratch allocation failed")
        buffers = []
        try:
            for declaration in (
                "unsigned char[1152]",
                "ecm_value[9]",
                "ecm_curve_family_info *",
                "ecm_atom *",
            ):
                buffers.append(ffi.new(declaration))
            for index in range(9):
                buffers[1][index].data = buffers[0] + 128 * index
            if lib.ecm_curve_family_faults(context, self._cancel_after):
                raise ValueError(
                    "invalid native CURVE_FAMILY cancellation seam"
                )
        except BaseException:
            lib.ecm_curve_family_destroy(context)
            for value in reversed(buffers):
                ffi.release(value)
            raise
        self.ffi, self.lib, self.context = ffi, lib, context
        self._buffers = buffers
        self._transport, self._values, self._info, self._atom = buffers

    def _register(self, program, budget):
        if program in self._programs:
            self.cache_hits += 1
            self._programs.move_to_end(program)
            return self._programs[program][0]
        verify_program(program)
        budget.consume(len(program.code) + 64 * program.slots + 512)
        ffi, lib = self.ffi, self.lib
        owners = []
        try:
            scalar = ffi.new("unsigned char[]", _bytes(program.scalar))
            owners.append(scalar)
            value = ffi.new("ecm_value *")
            owners.append(value)
            value.data = scalar
            value.size = max(1, (program.scalar.bit_length() + 7) // 8)
            code = ffi.new("unsigned char[]", program.code)
            owners.append(code)
            normalization = ffi.new(
                "unsigned short[]", list(program.normalize_slots)
            )
            owners.append(normalization)
            output = ffi.new("ecm_curve_family_program **")
            owners.append(output)
            status = lib.ecm_curve_family_program_create(
                output,
                value[0],
                code,
                len(program.code),
                program.slots,
                program.output,
                int(program.model == "hessian"),
                int(program.native_tripling),
                program.normalize_at,
                normalization,
                len(program.normalize_slots),
            )
            if status:
                if status == -2:
                    raise MemoryError(
                        "native CURVE_FAMILY program allocation failed"
                    )
                raise ValueError(
                    "native CURVE_FAMILY scalar/coordinate proof refused"
                )
            pointer = output[0]
        finally:
            for value in reversed(owners):
                ffi.release(value)
        size = 512 + len(program.code) + 2 * len(program.normalize_slots)
        try:
            while (
                self._programs
                and self._cache_bytes + size > PROGRAM_CACHE_BYTES
            ):
                _, (prior, charged) = self._programs.popitem(last=False)
                if self._destroy_program(prior):
                    raise RuntimeError(
                        "idle native CURVE_FAMILY program remains borrowed"
                    )
                self._cache_bytes -= charged
            self._programs[program] = pointer, size
        except BaseException:
            # C has copied the program, but Python has not retained ownership.
            # A failed cache allocation must not strand its native pointer.
            self._destroy_program(pointer)
            raise
        self._cache_bytes += size
        self.registrations += 1
        return pointer

    def _destroy_program(self, pointer):
        return self.lib.ecm_curve_family_program_destroy(pointer)

    def _read(self):
        if self.lib.ecm_curve_family_info_get(self.context, self._info):
            raise RuntimeError("native CURVE_FAMILY progress read refused")
        info = self._info[0]
        return {
            name: int(getattr(info, name))
            for name in (
                "status",
                "model",
                "output_extended",
                "position",
                "instructions",
                "calls",
                "work",
                "doubles",
                "triples",
                "additions",
            )
        }

    def _export(self, field, n, *, getter=None):
        if (self._get if getter is None else getter)(field):
            raise ValueError("native CURVE_FAMILY output is unavailable")
        size = int(self._atom.size)
        if not 1 <= size <= 128:
            raise ValueError("native CURVE_FAMILY output length is invalid")
        raw = self.ffi.buffer(self._atom.data, size)[:]
        if len(raw) > 1 and raw[0] == 0:
            raise ValueError("native CURVE_FAMILY output is not canonical")
        value = int.from_bytes(raw, "big")
        if value >= n:
            raise ValueError("native CURVE_FAMILY output exceeds its modulus")
        return value

    def _get(self, field):
        return self.lib.ecm_curve_family_get(self.context, field, self._atom)

    def multiply_batch(self, programs, point, a, d, n, budget, **options):
        """Retain full points across an ordered, scalar-checked sequence."""
        from .curve_native_sequence import multiply_batch

        return multiply_batch(
            self, programs, point, a, d, n, budget, **options
        )

    def multiply(
        self,
        program,
        point,
        a,
        d,
        n,
        budget,
        *,
        pooled=True,
        affine_base=False,
        cached_addends=True,
        normalized_table=False,
        coefficient_free=False,
        final=False,
    ):
        """Execute an exact full-point program with retained native scratch."""
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native CURVE_FAMILY owner is active")
        begun = False
        charged = 0
        try:
            options = (
                pooled,
                affine_base,
                cached_addends,
                normalized_table,
                coefficient_free,
                final,
            )
            if any(type(value) is not bool for value in options):
                raise ValueError(
                    "native CURVE_FAMILY arithmetic flags must be boolean"
                )
            if type(program) is not FullProgram:
                raise ValueError("invalid native CURVE_FAMILY program")
            if final and program.model != "edwards":
                raise ValueError("native fused XZ output requires Edwards")
            expected = 3 if program.model == "hessian" else 4
            if (
                type(n) is not int
                or n < 3
                or not n % 2
                or n.bit_length() > 1024
                or type(a) is not int
                or type(d) is not int
                or type(point) is not tuple
                or len(point) != expected
                or any(
                    type(value) is not int or not 0 <= value < n
                    for value in point
                )
            ):
                raise ValueError("invalid canonical native CURVE_FAMILY input")
            self._ensure_loaded(n, budget)
            poll_native_budget(budget, self)
            program_pointer = self._register(program, budget)
            for index, value in enumerate((n, a % n, d % n, *point)):
                raw = _bytes(value)
                self.ffi.memmove(self._values[index].data, raw, len(raw))
                self._values[index].size = len(raw)
            flags = (
                int(program.native_tripling)
                | (2 * coefficient_free)
                | (4 * cached_addends)
                | (8 * pooled)
                | (16 * affine_base)
                | (32 * normalized_table)
                | (64 * final)
            )
            begun = True
            self.native_entries += 1
            status = self.lib.ecm_curve_family_begin(
                self.context,
                program_pointer,
                self._values[0],
                self._values[1],
                self._values[2],
                self._values + 3,
                flags,
            )
            if status:
                raise ValueError("native CURVE_FAMILY curve input refused")
            actions = 32 if native_bulk_allowed(budget) else 1
            while True:
                info = self._read()
                from ..execution.ecm_workers import _base_budget

                work = info["work"]
                _base_budget(budget).record_incurred_work(work - charged)
                charged = work
                self.last_info = info
                poll_native_budget(budget, self)
                if info["status"] != 1:
                    break
                status = self.lib.ecm_curve_family_step(
                    self.context, 5, actions
                )
                if status < 0 and status != -3:
                    raise ValueError("native CURVE_FAMILY execution refused")
            if info["status"] == 3:
                divisor = self._export(4, n)
                if not 1 < divisor < n or n % divisor:
                    raise ArithmeticError("invalid native CURVE_FAMILY factor")
                return KernelResult(factor=divisor)
            if info["status"] == 4:
                return KernelResult(exceptional=True)
            if info["status"] == 5:
                raise InterruptedError(
                    "native CURVE_FAMILY execution was cancelled"
                )
            if info["status"] == 8:
                if not final:
                    raise ArithmeticError(
                        "unexpected native CURVE_FAMILY mapped output"
                    )
                return KernelResult(
                    mapped=tuple(self._export(index, n) for index in range(2))
                )
            if info["status"] != 2:
                raise ArithmeticError(
                    "native CURVE_FAMILY point membership failed"
                )
            result = tuple(self._export(index, n) for index in range(expected))
            return KernelResult(point=result)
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

    def close(self):
        if not self._lock.acquire(blocking=False):
            raise RuntimeError(
                "cannot close an active native CURVE_FAMILY owner"
            )
        try:
            close_resource_checks(self)
            if self.context is not None:
                self.lib.ecm_curve_family_destroy(self.context)
                self.context = None
            for pointer, _ in self._programs.values():
                if self._destroy_program(pointer):
                    raise RuntimeError(
                        "native CURVE_FAMILY program is still borrowed"
                    )
            self._programs.clear()
            self._cache_bytes = 0
            for value in reversed(self._buffers):
                self.ffi.release(value)
            self._buffers.clear()
            self.packet.close()
            self.lib = self.ffi = None
            self.closed = True
        finally:
            self._lock.release()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def __getstate__(self):
        raise TypeError(
            "native CURVE_FAMILY owners are private; "
            "checkpoint canonical search state"
        )
