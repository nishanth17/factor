"""Curve-specific full-point programs for resident curve-package native
execution.

Only exact operation graphs cross this boundary. Formula/model parameters
and point state belong to the executing owner, never to a scalar-program
cache.
"""

from dataclasses import dataclass
from hashlib import sha256
from struct import Struct

from .curve_exact_chains import MAX_BITS, MAX_NODES, verify

INSTRUCTION = Struct("<HHHBB")
VERSION = "f2-full-point-registers-v1"
EXTENDED = 1


@dataclass(frozen=True)
class FullProgram:
    scalar: int
    code: bytes
    slots: int
    output: int
    model: str
    normalize_at: int
    normalize_slots: tuple
    native_tripling: bool = True

    @property
    def identity(self):
        header = repr(
            (
                VERSION,
                self.scalar,
                self.slots,
                self.output,
                self.model,
                self.normalize_at,
                self.normalize_slots,
                self.native_tripling,
            )
        ).encode("ascii")
        return sha256(header + self.code).hexdigest()


def instructions(program):
    return INSTRUCTION.iter_unpack(program.code)


def verify_program(program):
    """Prove scalar action and extended-coordinate dependencies."""
    if type(program) is not FullProgram or program.model not in (
        "edwards",
        "hessian",
    ):
        raise ValueError("invalid full-point program/model")
    if type(program.native_tripling) is not bool:
        raise ValueError("invalid tripling capability")
    if (
        type(program.scalar) is not int
        or not 1 <= program.scalar < 2**MAX_BITS
        or type(program.code) is not bytes
        or len(program.code) % INSTRUCTION.size
        or len(program.code) > INSTRUCTION.size * MAX_NODES
        or type(program.slots) is not int
        or not 1 <= program.slots <= MAX_NODES + 1
        or type(program.output) is not int
        or not 0 <= program.output < program.slots
    ):
        raise ValueError("full-point program exceeds its structural domain")
    count = len(program.code) // INSTRUCTION.size
    if (
        type(program.normalize_at) is not int
        or not 0 <= program.normalize_at <= count
        or type(program.normalize_slots) is not tuple
        or len(program.normalize_slots) > 64
        or len(set(program.normalize_slots)) != len(program.normalize_slots)
        or any(
            type(slot) is not int or not 0 <= slot < program.slots
            for slot in program.normalize_slots
        )
    ):
        raise ValueError("invalid normalization frontier")
    values = [None] * program.slots
    extended = [False] * program.slots
    values[0], extended[0] = 1, True
    for index, (dest, left, right, operation, flags) in enumerate(
        instructions(program)
    ):
        if index == program.normalize_at and any(
            values[slot] is None for slot in program.normalize_slots
        ):
            raise ValueError("normalization reads an unavailable point")
        if max(dest, left, right) >= program.slots or flags & ~EXTENDED:
            raise ValueError("invalid register or coordinate flags")
        a, b = values[left], values[right]
        if a is None or b is None:
            raise ValueError("program reads an unavailable point")
        if operation in (2, 3):
            if left != right:
                raise ValueError("invalid unary instruction")
            if (
                operation == 3
                and program.model == "edwards"
                and not program.native_tripling
                and not extended[left]
            ):
                raise ValueError("composed tripling requires extended input")
            value = operation * a
        elif operation in (4, 5):
            if program.model == "edwards" and not (
                extended[left] and extended[right]
            ):
                raise ValueError("full addition requires extended operands")
            value = a + b if operation == 4 else a - b
        else:
            raise ValueError("unknown full-point operation")
        if not 0 < value <= 2 * program.scalar + 2:
            raise ValueError("invalid signed scalar intermediate")
        values[dest], extended[dest] = value, bool(flags & EXTENDED)
    if program.normalize_at == count and any(
        values[slot] is None for slot in program.normalize_slots
    ):
        raise ValueError("normalization reads an unavailable final point")
    if values[program.output] != program.scalar:
        raise ValueError("program does not produce its declared scalar")
    if program.model == "edwards" and not extended[program.output]:
        raise ValueError("published full-point output requires T")
    return True


def compile_full(
    chain, *, model="edwards", coordinate_scheduling=True, native_tripling=True
):
    """Allocate last-use registers without changing a verified action graph."""
    verify(chain)
    if model not in ("edwards", "hessian"):
        raise ValueError("unsupported full-point model")
    if type(coordinate_scheduling) is not bool:
        raise TypeError("coordinate scheduling must be boolean")
    if type(native_tripling) is not bool:
        raise TypeError("native tripling must be boolean")
    uses = [0] * (len(chain.actions) + 1)
    needs_extended = {chain.output}
    for operation, left, right in chain.actions:
        uses[left] += 1
        if operation in (4, 5):
            uses[right] += 1
            needs_extended.update((left, right))
        elif operation == 3 and not native_tripling:
            needs_extended.add(left)
    uses[chain.output] += 1
    table_nodes = {
        right
        for operation, _, right in chain.actions[chain.table_end :]
        if operation in (4, 5) and right <= chain.table_end
    }
    slots, free, count, code = {0: 0}, [], 1, bytearray()
    normalization = ()
    for index, (operation, left, right) in enumerate(chain.actions, 1):
        if index - 1 == chain.table_end:
            normalization = tuple(
                slots[node] for node in sorted(table_nodes) if node in slots
            )
        a, b = slots[left], slots[right]
        operands = (left, right) if operation in (4, 5) else (left,)
        for node in operands:
            uses[node] -= 1
            if uses[node] == 0:
                free.append(slots.pop(node))
        if free:
            destination = free.pop()
        else:
            destination, count = count, count + 1
        slots[index] = destination
        full = not coordinate_scheduling or index in needs_extended
        code.extend(
            INSTRUCTION.pack(
                destination, a, b, operation, EXTENDED if full else 0
            )
        )
    program = FullProgram(
        chain.scalar,
        bytes(code),
        count,
        slots[chain.output],
        model,
        chain.table_end,
        normalization,
        native_tripling,
    )
    verify_program(program)
    return program


def scalar_trace(program):
    """Expose the exact integer trace without curve arithmetic or pointers."""
    verify_program(program)
    values = [None] * program.slots
    values[0] = 1
    trace = []
    for dest, left, right, operation, _ in instructions(program):
        a, b = values[left], values[right]
        value = (
            operation * a
            if operation in (2, 3)
            else (a + b if operation == 4 else a - b)
        )
        values[dest] = value
        trace.append(value)
    return tuple(trace)
