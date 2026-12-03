"""Immutable exact coverage transport for the existing paired/wheel path.

Primality belongs to the private internal sieve contract. This verifier proves
coverage and geometry of that declared prime block, not arbitrary primality.
"""

from bisect import bisect_left
from dataclasses import dataclass
from hashlib import sha256
from math import gcd
from struct import Struct, iter_unpack

from .programs import CoverageBlock, ProgramBlock

VERSION = "f2-native-pair-coverage-v1"
RECORD = Struct("<QQQQ")
MAX_PRIMES = 32768


@dataclass(frozen=True)
class PairProgram:
    b1: int
    b2: int
    lo: int
    hi: int
    distance: int
    wheel: int
    primes: bytes
    records: bytes

    @property
    def identity(self):
        header = repr(
            (
                VERSION,
                self.b1,
                self.b2,
                self.lo,
                self.hi,
                self.distance,
                self.wheel,
                len(self.primes),
                len(self.records),
            )
        ).encode("ascii")
        return sha256(
            header + b"\0" + self.primes + b"\0" + self.records
        ).hexdigest()


def verify_program(program, budget=None):
    """Check each declared prime exactly once by an independent inverse map."""
    if type(program) is not PairProgram:
        raise ValueError("invalid native paired program")
    b1, b2, lo, hi, distance, wheel = (
        program.b1,
        program.b2,
        program.lo,
        program.hi,
        program.distance,
        program.wheel,
    )
    if (
        any(type(v) is not int for v in (b1, b2, lo, hi, distance, wheel))
        or not 2 <= b1 <= b2 < 2**32
        or not b1 < lo < hi <= b2 + 1
        or hi - lo > 65536
        or not 0 <= distance <= 131072
        or not 0 <= wheel <= 65536
        or type(program.primes) is not bytes
        or len(program.primes) % 8
        or len(program.primes) > 8 * MAX_PRIMES
        or type(program.records) is not bytes
        or len(program.records) % RECORD.size
        or len(program.records) // RECORD.size > len(program.primes) // 8
    ):
        raise ValueError("native paired program exceeds its bounded geometry")
    origin = b1 if b1 % 2 else b1 - 1
    if wheel:
        if (
            wheel % 2
            or distance != wheel // 2
            or (lo != b1 + 1 and lo % wheel != distance)
            or (hi != b2 + 1 and hi % wheel != distance)
        ):
            raise ValueError("native wheel program splits a complete cell")
        origin = 0
    elif distance and (distance < 2 or distance % 2 or 2 * distance >= origin):
        raise ValueError("native paired recurrence has invalid initialization")

    primes = tuple(value for (value,) in iter_unpack("<Q", program.primes))
    previous = lo - 1
    for index, prime in enumerate(primes):
        if budget is not None and not index % 256:
            budget.consume(0)
        if not previous < prime < hi or prime < lo or not prime % 2:
            raise ValueError("native paired prime vector is not canonical")
        previous = prime
    seen = bytearray(len(primes))
    previous_key = (-1, -1)
    for index, (center, offset, minus, plus) in enumerate(
        RECORD.iter_unpack(program.records)
    ):
        if budget is not None and not index % 256:
            budget.consume(0)
        if (center, offset) <= previous_key or not (minus or plus):
            raise ValueError("native paired records are unordered or empty")
        previous_key = center, offset
        for side, prime in enumerate((minus, plus)):
            if not prime:
                continue
            position = bisect_left(primes, prime)
            if (
                position == len(primes)
                or primes[position] != prime
                or seen[position]
            ):
                raise ValueError(
                    "native paired coverage repeats or invents a prime"
                )
            selected_center, selected_offset, selected_side = prime, 0, 0
            if distance and gcd(prime, 2 * distance) == 1:
                candidate = origin + (
                    (prime - origin + distance) // (2 * distance)
                ) * (2 * distance)
                delta = abs(prime - candidate)
                if delta and not (wheel and candidate == 0):
                    selected_center, selected_offset = candidate, delta
                    selected_side = int(prime > candidate)
            if (center, offset, side) != (
                selected_center,
                selected_offset,
                selected_side,
            ):
                raise ValueError(
                    "native paired center/offset/side proof failed"
                )
            seen[position] = 1
    if not all(seen):
        raise ValueError("native paired coverage omits a declared prime")
    return True


def compile_pairs(coverage, block, *, wheel=None, budget=None):
    """Bind existing immutable coverage to its exact internal prime block."""
    if (
        type(coverage) is not CoverageBlock
        or type(block) is not ProgramBlock
        or block.bound is not None
        or block.powers != b""
        or (coverage.lo, coverage.hi) != (block.lo, block.hi)
        or (wheel is not None and (type(wheel) is not int or wheel < 2))
    ):
        raise ValueError("incompatible native paired coverage source")
    program = PairProgram(
        coverage.b1,
        coverage.b2,
        block.lo,
        block.hi,
        coverage.distance,
        0 if wheel is None else wheel,
        block.primes,
        coverage.data,
    )
    verify_program(program, budget)
    return program
