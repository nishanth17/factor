"""Bounded Edwards kernels with explicit scale, map and cancellation guards."""

from dataclasses import dataclass
from math import gcd

from . import curve_edwards as reference
from .curve_edwards_schedule import projective_double
from .curve_families import _NonunitError
from .curve_optimized_plans import runs
from .curve_optimized_setup import invert_batch

GUARD_BLOCK = 256
POLL_ACTIONS = 32


class _ExceptionalError(Exception):
    pass


class _FactorFoundError(Exception):
    def __init__(self, divisor):
        self.divisor = int(divisor)


@dataclass(frozen=True)
class KernelResult:
    point: tuple | None = None
    mapped: tuple | None = None
    factor: int | None = None
    exceptional: bool = False


class Guards:
    """Retain at most one block; never discard saturated components."""

    def __init__(self, n, budget):
        self.n, self.budget, self.values = n, budget, []

    def add(self, value):
        self.values.append(value)
        if len(self.values) == GUARD_BLOCK:
            self.flush()

    def flush(self):
        if not self.values:
            return
        self.budget.consume(len(self.values) + 1)
        product = 1
        for value in self.values:
            product = product * value % self.n
        divisor = gcd(product, self.n)
        if 1 < divisor < self.n:
            raise _FactorFoundError(divisor)
        if divisor == self.n:
            for value in self.values:
                self.budget.consume(1)
                divisor = gcd(value, self.n)
                if 1 < divisor < self.n:
                    raise _FactorFoundError(divisor)
            raise _ExceptionalError
        self.values.clear()


def chart(point, n, budget, *, reuse=True):
    _, y, z, _ = point
    mapped = (z + y) % n, (z - y) % n
    return check_chart(mapped, n, budget, reuse=reuse)


def check_chart(mapped, n, budget, *, reuse=True):
    budget.consume(8)
    denominator_gcd = None
    for value in mapped:
        denominator_gcd = gcd(value, n)
        if 1 < denominator_gcd < n:
            return None, int(denominator_gcd)
    if not reuse:
        denominator_gcd = gcd(mapped[1], n)
    return (mapped if denominator_gcd == 1 else None), None


def cache_point(point, d, n, *, coefficient_free=False):
    x, y, z, t = point
    coefficient = 2 * t if coefficient_free else 2 * d * t
    return (y - x) % n, (y + x) % n, coefficient % n, 2 * z % n


def completed_add(
    point,
    cached,
    n,
    *,
    negative=False,
    normalized=False,
    coefficient_free=False,
):
    """Return E,F,G,H with output (EF,GH,FG,EH)."""
    x, y, z, t = point
    if t is None:
        raise ArithmeticError("addition requires extended coordinates")
    minus, plus, coefficient, scale = cached
    if negative:
        minus, plus, coefficient = plus, minus, -coefficient % n
    if coefficient_free:
        # HWCD-4 is not strongly unified. Every output FG remains guarded;
        # equal/identity exceptional cases replay from the saved Montgomery P.
        a, b = (y - x) * plus % n, (y + x) * minus % n
        c = z * coefficient % n
        dd = 2 * t % n if normalized else t * scale % n
        return (dd + c) % n, (b - a) % n, (b + a) % n, (dd - c) % n
    a, b = (y - x) * minus % n, (y + x) * plus % n
    c = t * coefficient % n
    dd = 2 * z % n if normalized else z * scale % n
    return (b - a) % n, (dd - c) % n, (dd + c) % n, (b + a) % n


def finish_add(completed, n, *, extended):
    e, f, g, h = completed
    return e * f % n, g * h % n, f * g % n, e * h % n if extended else None


def triple(point, n, *, extended):
    """a=-1 tpl-2015-c; projective and extended outputs use distinct scales."""
    x, y, z, _ = point
    axx, yy, zz = -x * x % n, y * y % n, z * z % n
    ap = (yy + axx) % n
    b = 2 * (2 * zz - ap) % n
    aa = ap * (yy - axx) % n
    xb, yb = axx * b % n, yy * b % n
    f, g = (aa - yb) % n, (aa + xb) % n
    xe, yh, zf = x * (yb + aa) % n, y * (xb - aa) % n, z * f % n
    if extended:
        zg = z * g % n
        return xe * zf % n, yh * zg % n, zf * zg % n, xe * yh % n
    return xe * f % n, yh * g % n, zf * g % n, None


def direct_double(point, n, guards):
    """Map a final doubling without X/T, guarding the cancelled G factor."""
    x, y, z, _ = point
    a, b, c = x * x % n, y * y % n, 2 * z * z % n
    g, h = (b - a) % n, (-a - b) % n
    f = (g - c) % n
    guards.add(f)
    guards.add(g)
    return (f + h) % n, (f - h) % n


def direct_add(completed, n, guards):
    _, f, g, h = completed
    # (Z+Y:Z-Y) = G(F+H:F-H). Both F and G must be units: this
    # preserves the full output-scale contract before cancelling G.
    guards.add(f)
    guards.add(g)
    return (f + h) % n, (f - h) % n


def _table(point, plan, d, n, config, budget, guards):
    count = (plan.maximum_digit + 1) // 2
    budget.consume(40 * count + 16)
    table = [point]
    guards.add(point[2])
    if count > 1:
        twice = reference.double(point, n)
        guards.add(twice[2])
        fixed = cache_point(twice, d, n)
        for index in range(1, count):
            if index % POLL_ACTIONS == 0:
                budget.consume(0)
            if config.table_readdition:
                value = finish_add(
                    completed_add(table[-1], fixed, n), n, extended=True
                )
            else:
                value = reference.add(table[-1], twice, d, n)
            guards.add(value[2])
            table.append(value)
    if config.normalized_table:
        reciprocals = invert_batch(
            tuple(p[2] for p in table), n, budget, first=config.inverse_first
        )
        budget.consume(4 * count)
        table = [
            (x * iz % n, y * iz % n, 1, t * iz % n)
            for (x, y, _, t), iz in zip(table, reciprocals)
        ]
    budget.consume(4 * count)
    cached = [
        cache_point(p, d, n, coefficient_free=config.coefficient_free)
        for p in table
    ]
    return table, cached


def _binary(point, plan, table, cached, n, config, budget, guards, direct):
    result, mapped = (0, 1, 1, 0), None
    # Signed carries can add a leading bit; derive exact represented length.
    remaining = sum(run for run, _ in runs(plan))
    actions = 0
    first = True
    for run, encoded in runs(plan):
        digit = encoded - 64
        if first and config.seed_leading:
            if run != 1 or digit <= 0:
                raise ArithmeticError("invalid leading scalar digit")
            result = table[(digit - 1) // 2]
            remaining -= 1
            first = False
            continue
        first = False
        for offset in range(run):
            if actions % POLL_ACTIONS == 0:
                budget.consume(0)
            actions += 1
            remaining -= 1
            final_double = remaining == 0 and digit == 0
            if direct and final_double:
                mapped = direct_double(result, n, guards)
            else:
                extended = (offset == run - 1 and digit != 0) or remaining == 0
                result = projective_double(result, n, extended=extended)
                guards.add(result[2])
        if digit:
            if actions % POLL_ACTIONS == 0:
                budget.consume(0)
            completed = completed_add(
                result,
                cached[(abs(digit) - 1) // 2],
                n,
                negative=digit < 0,
                normalized=config.normalized_table,
                coefficient_free=config.coefficient_free,
            )
            if direct and remaining == 0:
                mapped = direct_add(completed, n, guards)
            else:
                result = finish_add(completed, n, extended=remaining == 0)
                guards.add(result[2])
            actions += 1
    return result, mapped


def _mixed(point, plan, cached, d, n, config, budget, guards, direct):
    result, mapped = (0, 1, 1, 0), None
    operations = plan.operations
    start = 0
    if config.seed_leading:
        result, start = point, 1
    for index in range(start, len(operations)):
        if (index - start) % POLL_ACTIONS == 0:
            budget.consume(0)
        action = operations[index]
        final = index == len(operations) - 1
        next_action = None if final else operations[index + 1]
        extended = (
            final
            or next_action in (4, 5)
            or (next_action == 3 and not config.tripling)
        )
        if action == 2:
            if direct and final:
                mapped = direct_double(result, n, guards)
                continue
            result = projective_double(result, n, extended=extended)
        elif action == 3:
            if config.tripling:
                result = triple(result, n, extended=extended)
            else:
                twice = reference.double(result, n)
                guards.add(twice[2])
                result = reference.add(twice, result, d, n)
        else:
            completed = completed_add(
                result,
                cached[0],
                n,
                negative=action == 5,
                normalized=config.normalized_table,
                coefficient_free=config.coefficient_free,
            )
            if direct and final:
                mapped = direct_add(completed, n, guards)
                continue
            result = finish_add(completed, n, extended=extended)
        guards.add(result[2])
    return result, mapped


def multiply(point, plan, d, n, config, budget, *, final=False):
    """Execute a finite certificate; the calling search owns recovery."""
    original_n = n
    if config.backend == "gmpy2":
        import gmpy2

        budget.consume(6)
        n, d = gmpy2.mpz(n), gmpy2.mpz(d)
        point = tuple(gmpy2.mpz(value) for value in point)
    guards = Guards(n, budget)
    budget.consume(40 * plan.actions + 32)
    try:
        table, cached = _table(point, plan, d, n, config, budget, guards)
        direct = final and config.direct_handoff
        if plan.mixed:
            result, mapped = _mixed(
                point, plan, cached, d, n, config, budget, guards, direct
            )
        else:
            result, mapped = _binary(
                point, plan, table, cached, n, config, budget, guards, direct
            )
        if not config.trusted_points:
            budget.consume(16)
            reference.verify(result, d, n)
        if mapped is None:
            mapped = (result[2] + result[1]) % n, (result[2] - result[1]) % n
        if config.pooled_gcd:
            guards.add(mapped[0])
            guards.add(mapped[1])
            guards.flush()
        else:
            guards.flush()
            mapped, factor = check_chart(
                mapped, n, budget, reuse=config.reuse_chart_gcd
            )
            if factor:
                raise _FactorFoundError(factor)
            if mapped is None:
                raise _ExceptionalError
        full = None if direct else tuple(int(v) for v in result)
        return KernelResult(point=full, mapped=tuple(int(v) for v in mapped))
    except _FactorFoundError as error:
        return KernelResult(factor=error.divisor, exceptional=True)
    except _NonunitError as error:
        factor = int(error.divisor) if error.divisor < original_n else None
        return KernelResult(factor=factor, exceptional=True)
    except _ExceptionalError:
        return KernelResult(exceptional=True)
