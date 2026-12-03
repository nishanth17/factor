"""Resident exact compact-chain batches and strict unit-prime recovery."""

from dataclasses import dataclass
from math import isqrt

from . import chain_records
from .curve_native import PROGRAM_CACHE_BYTES, NativeFullPoints
from .native_packet import _bytes
from .native_resources import native_bulk_allowed, poll_native_budget


@dataclass(frozen=True)
class DifferentialUnit:
    prime: int
    power: int
    fast: chain_records.Record
    fast_masks: bytes
    unit: chain_records.Record
    unit_masks: bytes


@dataclass(frozen=True)
class DifferentialProgram:
    units: tuple


def verify_program(program):
    """Bind immutable scalar/frontier proofs to exact residual valuations."""
    if type(program) is not DifferentialProgram or not (
        type(program.units) is tuple and 1 <= len(program.units) <= 16
    ):
        raise ValueError("invalid native differential batch")
    for entry in program.units:
        if (
            type(entry) is not DifferentialUnit
            or type(entry.prime) is not int
            or type(entry.power) is not int
            or not 2 <= entry.prime <= entry.power < 2**32
            or any(
                entry.prime % divisor == 0
                for divisor in range(2, isqrt(entry.prime) + 1)
            )
        ):
            raise ValueError("invalid native residual prime power")
        remaining = entry.power
        while remaining > 1 and remaining % entry.prime == 0:
            remaining //= entry.prime
        if remaining != 1:
            raise ValueError("residual power has another prime factor")
        for scalar, record, masks in (
            (entry.power, entry.fast, entry.fast_masks),
            (entry.prime, entry.unit, entry.unit_masks),
        ):
            chain_records.verify_frontier(record, masks)
            if record.scalar != scalar:
                raise ValueError("differential scalar/valuation mismatch")
    return True


def compile_batch(powers, plans, budget, *, family="prac", retain=True):
    """Compile the existing PRAC/Lucas/CF plans without rewriting chains."""
    if not 1 <= len(powers) <= 16:
        raise ValueError("differential chunk exceeds batch16")
    units = []
    for prime, power in powers:
        fast, fast_masks = plans.get(power, family, budget, retain)
        unit, unit_masks = plans.get(prime, family, budget, retain)
        units.append(
            DifferentialUnit(prime, power, fast, fast_masks, unit, unit_masks)
        )
    result = DifferentialProgram(tuple(units))
    verify_program(result)
    return result


class NativeDifferentialBatch(NativeFullPoints):
    """Checked imports, terminal exports and resident differential loops."""

    identity = "f2-c-gmp-differential-v1"

    def _begin_native(self, pointer, model, pooled):
        return self.lib.ecm_curve_family_differential_begin(
            self.context,
            pointer,
            *self._values[0:5],
            int(model == "cubic"),
            int(pooled),
        )

    def _ensure_loaded(self, n, budget):
        super()._ensure_loaded(n, budget)
        if (
            self.packet.manifest.get("curve_family_differential_abi") != 1
            or self.lib.ecm_curve_family_differential_abi() != 1
        ):
            raise ValueError("native differential ABI mismatch")

    def _destroy_program(self, pointer):
        return self.lib.ecm_curve_family_differential_program_destroy(pointer)

    def _get(self, field):
        return self.lib.ecm_curve_family_differential_get(
            self.context, field, self._atom
        )

    def _register(self, program, budget):
        if program in self._programs:
            self.cache_hits += 1
            self._programs.move_to_end(program)
            return self._programs[program][0]
        verify_program(program)
        size = 1024 + sum(
            len(entry.fast.code)
            + len(entry.fast_masks)
            + len(entry.unit.code)
            + len(entry.unit_masks)
            + 128
            for entry in program.units
        )
        budget.consume(size + 512)
        ffi, lib = self.ffi, self.lib
        owners = []
        try:
            units = ffi.new("ecm_curve_unit[]", len(program.units))
            owners.append(units)
            output = ffi.new("ecm_curve_family_differential_program **")
            owners.append(output)
            for target, entry in zip(units, program.units):
                target.prime, target.power = entry.prime, entry.power
                for dest, record, masks in (
                    (target.fast, entry.fast, entry.fast_masks),
                    (target.unit, entry.unit, entry.unit_masks),
                ):
                    code = ffi.new("unsigned char[]", record.code)
                    owners.append(code)
                    frontier = ffi.new("unsigned char[]", masks)
                    owners.append(frontier)
                    dest.code, dest.masks = code, frontier
                    dest.code_size, dest.masks_size = (
                        len(record.code),
                        len(masks),
                    )
                    dest.slots, dest.output = record.slots, record.output
            status = lib.ecm_curve_family_differential_program_create(
                output, units, len(program.units)
            )
            if status == -2:
                raise MemoryError("native differential allocation failed")
            if status:
                raise ValueError("native differential scalar/frontier refused")
            pointer = output[0]
        finally:
            for value in reversed(owners):
                ffi.release(value)
        try:
            while (
                self._programs
                and self._cache_bytes + size > PROGRAM_CACHE_BYTES
            ):
                _, (prior, charged) = self._programs.popitem(last=False)
                if self._destroy_program(prior):
                    raise RuntimeError(
                        "native differential program is borrowed"
                    )
                self._cache_bytes -= charged
            self._programs[program] = pointer, size
        except BaseException:
            self._destroy_program(pointer)
            raise
        self._cache_bytes += size
        self.registrations += 1
        return pointer

    def batch(
        self,
        program,
        point,
        n,
        alpha,
        budget,
        *,
        beta=1,
        model="montgomery",
        pooled=True,
    ):
        """Return (point, proper_factor, replayed) as in differential.batch.

        For Montgomery, alpha is the actual a24 and beta must be one. Cubic
        mode uses its actual alpha/beta with the distinct translated equation.
        Inputs at this import boundary must already be canonical integers.
        """
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native differential owner is active")
        begun, charged = False, 0
        from ..execution.ecm_workers import _base_budget

        try:
            if (
                type(n) is not int
                or not 3 <= n < 2**1024
                or not n % 2
                or type(point) is not tuple
                or len(point) != 2
                or any(type(v) is not int or not 0 <= v < n for v in point)
                or point == (0, 0)
                or any(
                    type(v) is not int or not 0 <= v < n for v in (alpha, beta)
                )
                or model not in ("montgomery", "cubic")
                or (model == "montgomery" and beta != 1)
                or type(pooled) is not bool
            ):
                raise ValueError("invalid native differential import")
            self._ensure_loaded(n, budget)
            pointer = self._register(program, budget)
            for index, value in enumerate((n, *point, alpha, beta)):
                raw = _bytes(value)
                self.ffi.memmove(self._values[index].data, raw, len(raw))
                self._values[index].size = len(raw)
            poll_native_budget(budget, self)
            begun = True
            self.native_entries += 1
            if self._begin_native(pointer, model, pooled):
                raise ValueError("native differential import refused")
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
                    raise ValueError("native differential execution refused")
            replayed = bool(
                self.lib.ecm_curve_family_differential_replayed(self.context)
            )
            if info["status"] == 3:
                factor = self._export(2, n)
                if not 1 < factor < n or n % factor:
                    raise ArithmeticError("invalid native differential factor")
                return None, factor, replayed
            if info["status"] == 4:
                return None, None, replayed
            if info["status"] == 5:
                raise InterruptedError(
                    "native differential execution cancelled"
                )
            if info["status"] != 2:
                raise ArithmeticError("native differential arithmetic failed")
            return tuple(self._export(i, n) for i in range(2)), None, replayed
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


class NativeLadderReplay(NativeDifferentialBatch):
    """V4 binary prime-unit recovery, observing only each final Z GCD."""

    identity = "f2-c-gmp-ladder-replay-v1"

    def _ensure_loaded(self, n, budget):
        super()._ensure_loaded(n, budget)
        if (
            self.packet.manifest.get("curve_family_ladder_replay_abi") != 1
            or self.lib.ecm_curve_family_ladder_replay_abi() != 1
        ):
            raise ValueError("native ladder replay ABI mismatch")

    def _begin_native(self, pointer, model, pooled):
        if model != "montgomery" or not pooled:
            raise ValueError("native ladder replay requires its exact mode")
        return self.lib.ecm_curve_family_differential_begin(
            self.context,
            pointer,
            *self._values[0:5],
            0,
            2,
        )

    def replay(self, program, point, n, a24, budget):
        """Return (point, factor) after the exact saved prime valuations."""
        point, factor, _ = self.batch(program, point, n, a24, budget)
        return point, factor
