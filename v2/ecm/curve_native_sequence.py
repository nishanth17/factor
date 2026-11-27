"""Bounded retained full-program execution with exact scalar boundaries."""

from dataclasses import dataclass

from ..execution.ecm_workers import _base_budget
from .curve_native_programs import FullProgram
from .native_packet import _bytes
from .native_resources import native_bulk_allowed, poll_native_budget


@dataclass(frozen=True)
class SequenceResult:
    point: tuple | None
    mapped: tuple | None
    factor: int | None
    exceptional: bool
    completed: int
    attempted: int


def multiply_batch(
    owner,
    programs,
    point,
    a,
    d,
    n,
    budget,
    *,
    mapped=None,
    pooled=True,
    affine_base=False,
    cached_addends=True,
    normalized_table=False,
    coefficient_free=False,
    final=False,
):
    """Publish one checked boundary; never export intermediate full points.

    Exceptional output is the actual safe state before the failed scalar.
    ``attempted`` includes that failed scalar, while ``completed`` does not.
    Cancellation publishes no point and still settles every incurred charge.
    """
    if not owner._lock.acquire(blocking=False):
        raise RuntimeError("native F2 owner is active")
    begun, charged, pointers = False, 0, None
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
            raise ValueError("native F2 arithmetic flags must be boolean")
        if (
            type(programs) is not tuple
            or not 1 <= len(programs) <= 16
            or any(type(program) is not FullProgram for program in programs)
        ):
            raise ValueError("invalid native F2 program sequence")
        first = programs[0]
        if any(
            (program.model, program.native_tripling)
            != (first.model, first.native_tripling)
            for program in programs
        ) or (final and first.model != "edwards"):
            raise ValueError("incompatible native F2 sequence models/flags")
        fields = 3 if first.model == "hessian" else 4
        if (
            type(n) is not int
            or not 3 <= n < 2**1024
            or not n % 2
            or type(a) is not int
            or type(d) is not int
            or type(point) is not tuple
            or len(point) != fields
            or (fields == 3 and mapped is not None)
            or (
                fields == 4 and (type(mapped) is not tuple or len(mapped) != 2)
            )
        ):
            raise ValueError("invalid canonical native F2 sequence input")
        if any(
            type(value) is not int or not 0 <= value < n
            for value in (*point, *(mapped or ()))
        ):
            raise ValueError("invalid canonical native F2 sequence coordinate")
        owner._ensure_loaded(n, budget)
        if (
            owner.packet.manifest.get("f2_sequence_abi") != 1
            or owner.lib.b4_f2_sequence_abi() != 1
        ):
            raise ValueError("native F2 sequence ABI mismatch")
        poll_native_budget(budget, owner)
        # Every selected program fits the fixed cache simultaneously: at most
        # 16 * (512 + 8*2048 + 2*64) = 272384 bytes, below 1 MiB. LRU hits
        # move selected entries after unselected ones before later eviction.
        pointers = owner.ffi.new(
            "b4_f2_program *[]",
            [owner._register(program, budget) for program in programs],
        )
        for index, value in enumerate((n, a % n, d % n, *point)):
            raw = _bytes(value)
            owner.ffi.memmove(owner._values[index].data, raw, len(raw))
            owner._values[index].size = len(raw)
        if mapped is not None:
            for index, value in enumerate(mapped, 7):
                raw = _bytes(value)
                owner.ffi.memmove(owner._values[index].data, raw, len(raw))
                owner._values[index].size = len(raw)
        flags = (
            int(first.native_tripling)
            | 2 * coefficient_free
            | 4 * cached_addends
            | 8 * pooled
            | 16 * affine_base
            | 32 * normalized_table
            | 64 * final
        )
        begun = True
        owner.native_entries += 1
        status = owner.lib.b4_f2_sequence_begin(
            owner.context,
            pointers,
            len(programs),
            *owner._values[0:3],
            owner._values + 3,
            owner._values + 7 if mapped is not None else owner.ffi.NULL,
            flags,
        )
        if status == -2:
            raise MemoryError("native F2 sequence allocation failed")
        if status:
            raise ValueError("native F2 sequence input refused")
        actions = 32 if native_bulk_allowed(budget) else 1
        while True:
            info = owner._read()
            info.update(
                zip(
                    ("completed", "attempted", "sequence_position", "count"),
                    (
                        int(owner.lib.b4_f2_sequence_stat(owner.context, i))
                        for i in range(4)
                    ),
                )
            )
            _base_budget(budget).record_incurred_work(info["work"] - charged)
            charged = info["work"]
            owner.last_info = info
            poll_native_budget(budget, owner)
            if info["status"] != 1:
                break
            status = owner.lib.b4_f2_step(owner.context, 5, actions)
            if status < 0 and status != -3:
                raise ValueError("native F2 sequence execution refused")
        if info["status"] == 5:
            raise InterruptedError("native F2 sequence was cancelled")
        if info["status"] not in (2, 3, 4, 8):
            raise ArithmeticError("native F2 sequence membership failed")

        def export(field):
            return owner._export(
                field,
                n,
                getter=lambda index: owner.lib.b4_f2_sequence_get(
                    owner.context, index, owner._atom
                ),
            )

        factor = export(4) if info["status"] == 3 else None
        if factor is not None and (not 1 < factor < n or n % factor):
            raise ArithmeticError("invalid native F2 sequence factor")
        if not 0 <= info["completed"] <= info["attempted"] <= len(programs):
            raise ArithmeticError("invalid native F2 sequence coverage")
        return SequenceResult(
            point=None
            if info["status"] == 8
            else tuple(export(i) for i in range(fields)),
            mapped=tuple(export(i) for i in (5, 6)) if fields == 4 else None,
            factor=factor,
            exceptional=info["status"] == 4,
            completed=info["completed"],
            attempted=info["attempted"],
        )
    finally:
        try:
            if begun:
                try:
                    info = owner._read()
                    _base_budget(budget).record_incurred_work(
                        info["work"] - charged
                    )
                    if owner.last_info is not None:
                        info.update(
                            (
                                key,
                                int(
                                    owner.lib.b4_f2_sequence_stat(
                                        owner.context, index
                                    )
                                ),
                            )
                            for index, key in enumerate(
                                (
                                    "completed",
                                    "attempted",
                                    "sequence_position",
                                    "count",
                                )
                            )
                        )
                    owner.last_info = info
                finally:
                    owner.lib.b4_f2_abort(owner.context)
        finally:
            if pointers is not None:
                owner.ffi.release(pointers)
            owner._lock.release()
