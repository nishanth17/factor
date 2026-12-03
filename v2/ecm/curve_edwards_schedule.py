"""Scheduled HWCD arithmetic and bounded immutable curve-package scalar plans.

The projective/extended schedule follows the dependency in the formulas:
only addition reads T. Readdition caches retain projective Z and introduce
no normalization, inversion or additional exceptional denominator.
"""

from dataclasses import dataclass
from math import gcd

from . import curve_edwards as reference

PLAN_MEMORY = 1024**2
PLAN_ENTRY_BYTES = 2048


@dataclass(frozen=True)
class ScalarPlan:
    """Trusted, locally compiled scalar certificate; never deserialized."""

    scalar: int
    width: int
    digits: bytes
    actions: int


def compile_plan(scalar, width, budget):
    budget.consume(4 * scalar.bit_length() + 16)
    digits = reference.signed_digits(scalar, width)
    return ScalarPlan(
        scalar,
        width,
        bytes(d + 8 for d in digits),
        len(digits) + sum(d != 0 for d in digits),
    )


class ScalarPlans:
    """Search-owned capped store; uncached plans remain fully charged."""

    def __init__(self, *, memory_bytes=PLAN_MEMORY):
        if (
            type(memory_bytes) is not int
            or not 4096 <= memory_bytes <= PLAN_MEMORY
        ):
            raise ValueError(
                "signed plan store exceeds its CURVE_FAMILY reserve"
            )
        self.memory_bytes, self.used_bytes = memory_bytes, 4096
        self.plans = {}
        self.hits = self.misses = self.unretained = 0

    def get(self, scalar, width, budget, *, retain=True):
        if (
            type(scalar) is not int
            or not 1 <= scalar < 2**reference.MAX_SCALAR_BITS
            or type(width) is not int
            or width not in (2, 4)
        ):
            raise ValueError("invalid signed-plan key")
        budget.consume(1)
        key = scalar, width
        if retain and key in self.plans:
            self.hits += 1
            return self.plans[key]
        plan = compile_plan(scalar, width, budget)
        # Publication follows complete charged verification. Immutable bytes
        # have <=289 entries; 2 KiB reserves the key, record and dict overhead.
        self.misses += 1
        if retain and self.used_bytes + PLAN_ENTRY_BYTES <= self.memory_bytes:
            self.plans[key] = plan
            self.used_bytes += PLAN_ENTRY_BYTES
        else:
            self.unretained += 1
        return plan


def projective_double(point, n, *, extended):
    """Same X,Y,Z as HWCD doubling; T is absent until an operation needs it."""
    x, y, z, _ = point
    a, b, c = x * x % n, y * y % n, 2 * z * z % n
    e = ((x + y) ** 2 - a - b) % n
    g = (b - a) % n
    f, h = (g - c) % n, (-a - b) % n
    return e * f % n, g * h % n, f * g % n, e * h % n if extended else None


def cache_point(point, d, n):
    x, y, z, t = point
    return (y - x) % n, (y + x) % n, 2 * d * t % n, 2 * z % n


def cached_add(point, cached, n, *, negative, extended):
    """Projective readdition; negation swaps Y±X and negates cached 2dT."""
    x, y, z, t = point
    if t is None:
        raise ArithmeticError("addition requires an extended input")
    minus, plus, coefficient, scale = cached
    if negative:
        minus, plus, coefficient = plus, minus, -coefficient % n
    a, b = (y - x) * minus % n, (y + x) * plus % n
    c, dd = t * coefficient % n, z * scale % n
    e, f, g, h = (b - a) % n, (dd - c) % n, (dd + c) % n, (b + a) % n
    return e * f % n, g * h % n, f * g % n, e * h % n if extended else None


def multiply(point, plan, d, n, budget, *, scheduled):
    """Execute one trusted plan with the v2 scale/recovery contract intact."""
    width, digits = plan.width, plan.digits
    budget.consume(32 * (plan.actions + (4 if width == 4 else 0)))
    guards, table = [point[2]], [point]
    if width == 4:
        twice = reference.double(point, n)
        guards.append(twice[2])
        for _ in range(3):
            table.append(reference.add(table[-1], twice, d, n))
            guards.append(table[-1][2])
    cached = None
    if scheduled:
        budget.consume(4 * len(table))
        cached = [cache_point(value, d, n) for value in table]
    result = (0, 1, 1, 0)
    for index in range(len(digits) - 1, -1, -1):
        digit = digits[index] - 8
        final = index == 0
        if scheduled:
            result = projective_double(
                result, n, extended=bool(digit) or final
            )
        else:
            result = reference.double(result, n)
        guards.append(result[2])
        if digit:
            selected = (abs(digit) - 1) // 2
            if scheduled:
                result = cached_add(
                    result,
                    cached[selected],
                    n,
                    negative=digit < 0,
                    extended=final,
                )
            else:
                value = table[selected]
                if digit < 0:
                    x, y, z, t = value
                    value = -x % n, y, z, -t % n
                result = reference.add(result, value, d, n)
            guards.append(result[2])
    budget.consume(len(guards) + 1)
    product = 1
    for value in guards:
        product = product * value % n
    divisor = gcd(product, n)
    if 1 < divisor < n:
        return None, divisor, True
    if divisor == n:
        for value in guards:
            budget.consume(1)
            divisor = gcd(value, n)
            if 1 < divisor < n:
                return None, divisor, True
        return None, None, True
    budget.consume(16)
    reference.verify(result, d, n)
    return result, None, False
