"""Bound-owned compact scalar certificates and exact finite recodings."""

from dataclasses import dataclass
from struct import calcsize, iter_unpack, pack, unpack_from

MAX_SCALAR_BITS = 512_000
CACHE_BYTES = 1024**2
HEADER = "<IIIIHBB"
HEADER_BYTES = calcsize(HEADER)
FRACTIONAL_DIGITS = (3, 5, 7, 9, 11, 15, 21, 31)


@dataclass(frozen=True, slots=True)
class Plan:
    scalar: int
    maximum_digit: int
    operations: bytes
    actions: int
    mixed: bool
    sparse: bool


def _digits(scalar, maximum, budget):
    """Signed fractional window: fall back one bit if the digit is absent."""
    width = (2 * maximum + 1).bit_length()
    modulus = 1 << width
    current, digits = scalar, bytearray()
    while current:
        if len(digits) % 1024 == 0:
            budget.consume(0)
        digit = 0
        if current & 1:
            digit = current % modulus
            if digit > maximum:
                digit -= modulus
            if abs(digit) > maximum:
                digit = current % (modulus // 2)
                if digit > maximum:
                    digit -= modulus // 2
            current -= digit
        digits.append(digit + 64)
        current //= 2
    # Horner reconstruction avoids quadratic shifts of every low-order term.
    value = 0
    for index, encoded in enumerate(reversed(digits)):
        if index % 1024 == 0:
            budget.consume(0)
        value = 2 * value + encoded - 64
    if value != scalar:
        raise ArithmeticError("invalid fractional signed recoding")
    return digits


def _runs(digits, budget):
    encoded, run = bytearray(), 0
    for index, digit in enumerate(reversed(digits)):
        if index % 1024 == 0:
            budget.consume(0)
        run += 1
        if digit != 64 or run == 65535:
            encoded.extend(pack("<HB", run, digit))
            run = 0
    if run:
        encoded.extend(pack("<HB", run, 64))
    return bytes(encoded)


def _mixed(scalar, budget):
    current, reversed_actions = scalar, bytearray()
    while current > 1:
        if len(reversed_actions) % 1024 == 0:
            budget.consume(0)
        if current % 2 == 0:
            current //= 2
            reversed_actions.append(2)
        elif current % 3 == 0:
            current //= 3
            reversed_actions.append(3)
        elif current % 6 == 1:
            current -= 1
            reversed_actions.append(4)
        else:
            current += 1
            reversed_actions.append(5)
    operations = bytes([4]) + bytes(reversed(reversed_actions))
    value = 0
    for index, action in enumerate(operations):
        if index % 1024 == 0:
            budget.consume(0)
        value = (
            value * action
            if action in (2, 3)
            else value + (1 if action == 4 else -1)
        )
    if value != scalar:
        raise ArithmeticError("invalid mixed 2/3 scalar certificate")
    actions = sum(3 if action == 3 else 1 for action in operations)
    return Plan(scalar, 1, operations, actions, True, False)


def compile_plan(scalar, config, budget):
    if (
        type(scalar) is not int
        or scalar < 1
        or scalar.bit_length() > MAX_SCALAR_BITS
    ):
        raise ValueError("scalar exceeds the v4 finite domain")
    if config.stage_one_model != "edwards":
        budget.consume(4 * scalar.bit_length() + 16)
        operations = bytes(int(bit) for bit in bin(scalar)[3:])
        return Plan(
            scalar, 1, operations, 2 * len(operations) + 1, False, False
        )
    if config.scalar_strategy == "mixed23":
        budget.consume(12 * scalar.bit_length() + 32)
        return _mixed(scalar, budget)
    maxima = (
        FRACTIONAL_DIGITS
        if config.window == "fractional"
        else ((1 << (config.signed_width - 1)) - 1,)
    )
    best = None
    for maximum in maxima:
        budget.consume(8 * scalar.bit_length() + 32)
        digits = _digits(scalar, maximum, budget)
        additions = sum(digit != 64 for digit in digits)
        # A fixed symbolic selection rule, not a measured runtime model.
        # Includes ordinary table and guard work; all candidate builds count.
        score = 8 * len(digits) + 9 * additions + 11 * ((maximum - 1) // 2)
        if best is None or score < best[0]:
            operations = (
                _runs(digits, budget)
                if config.sparse_digits
                else bytes(reversed(digits))
            )
            best = (
                score,
                Plan(
                    scalar,
                    maximum,
                    operations,
                    len(digits) + additions,
                    False,
                    config.sparse_digits,
                ),
            )
    return best[1]


def scalar_product(powers, budget, *, balanced):
    """Bounded product-tree preparation for long chunks; exact in both arms."""
    budget.consume(len(powers))
    if not balanced or len(powers) < 64:
        result = 1
        for index, (_, power) in enumerate(powers):
            if index % 256 == 0:
                budget.consume(0)
            result *= power
        return result
    values = [power for _, power in powers]
    while len(values) > 1:
        next_level = []
        for index in range(0, len(values) - 1, 2):
            if index % 256 == 0:
                budget.consume(0)
            next_level.append(values[index] * values[index + 1])
        if len(values) % 2:
            next_level.append(values[-1])
        values = next_level
    return values[0]


def runs(plan):
    if plan.mixed:
        raise ValueError("mixed chains do not have binary runs")
    if plan.sparse:
        yield from iter_unpack("<HB", plan.operations)
    else:
        for digit in plan.operations:
            yield 1, digit


class ChunkPlans:
    """A contiguous prefix of trusted bound/chunk records; never serialized.

    Each record is one bytes object, including prime/power pairs, scalar and
    operations. The per-entry 128-byte allowance covers its header, reference
    and list over-allocation; a separate 16 MiB search reserve covers live
    decode/compiler/guard scratch. Overflow never evicts useful prefixes.
    """

    def __init__(self, *, memory_bytes=CACHE_BYTES):
        if (
            type(memory_bytes) is not int
            or not 4096 <= memory_bytes <= CACHE_BYTES
        ):
            raise ValueError("invalid compact-plan allowance")
        self.memory_bytes, self.used_bytes = memory_bytes, 4096
        self.records = []
        self.final_index = None
        self.hits = self.misses = self.unretained = 0

    def get(self, index, budget):
        budget.consume(1)
        if not 0 <= index < len(self.records):
            return None
        data = self.records[index]
        ns, no, count, actions, maximum, mixed, sparse = unpack_from(
            HEADER, data
        )
        budget.consume(len(data) // 32 + count + 1)
        start = HEADER_BYTES
        scalar = int.from_bytes(data[start : start + ns], "little")
        start += ns
        powers = list(iter_unpack("<II", data[start : start + 8 * count]))
        start += 8 * count
        operations = data[start : start + no]
        self.hits += 1
        return Plan(
            scalar, maximum, operations, actions, bool(mixed), bool(sparse)
        ), powers

    def put(self, index, plan, powers, budget, *, retain=True):
        self.misses += 1
        ns = (plan.scalar.bit_length() + 7) // 8
        length = HEADER_BYTES + ns + 8 * len(powers) + len(plan.operations)
        reserve = 128 + length
        if (
            not retain
            or index != len(self.records)
            or self.used_bytes + reserve > self.memory_bytes
        ):
            self.unretained += 1
            return
        budget.consume(length // 32 + 2 * len(powers) + 1)
        data = b"".join(
            (
                pack(
                    HEADER,
                    ns,
                    len(plan.operations),
                    len(powers),
                    plan.actions,
                    plan.maximum_digit,
                    plan.mixed,
                    plan.sparse,
                ),
                plan.scalar.to_bytes(ns, "little"),
                b"".join(pack("<II", prime, power) for prime, power in powers),
                plan.operations,
            )
        )
        # Publish only complete, charged records. An interrupted construction
        # leaves earlier records intact and incurs no unrecorded live entry.
        self.records.append(data)
        self.used_bytes += reserve
