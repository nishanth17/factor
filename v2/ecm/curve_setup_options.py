"""Checked setup ablations for the same finite Suyama-11 parameter stream."""

from math import gcd

from .curve_families import (
    AUX_A,
    AUX_B,
    MAX_INPUT_BITS,
    PARAMETER_CAPACITY,
    SAMPLING_VERSION,
    CurvePackage,
    SetupOutcome,
    _double,
    _inverse,
    _NonunitError,
    _unit,
    _units,
    auxiliary_point,
    digest,
    parameter_for,
    setup_suyama11,
)


def batch_inverse(values, n, budget):
    """Invert units together; inspect every component before saturation."""
    _units(tuple((v, "batch denominator") for v in values), n, budget)
    budget.consume(3 * len(values))
    prefixes, product = [], 1
    for value in values:
        prefixes.append(product)
        product = product * value % n
    inverse = _inverse(product, n, budget, "batch product")
    result = [0] * len(values)
    for index in range(len(values) - 1, -1, -1):
        result[index] = inverse * prefixes[index] % n
        inverse = inverse * values[index] % n
    return result


def auxiliary_add(left, right, n, budget):
    """Jacobian addition, with uniform infinity and checked H/R branches."""
    budget.consume(64)
    x1, y1, z1 = left
    x2, y2, z2 = right
    if z1 == 0:
        return right
    if z2 == 0:
        return left
    z1s, z2s = z1 * z1 % n, z2 * z2 % n
    u1, u2 = x1 * z2s % n, x2 * z1s % n
    s1, s2 = y1 * z2 * z2s % n, y2 * z1 * z1s % n
    h, r = (u2 - u1) % n, (s2 - s1) % n
    divisor = gcd(h, n)
    if 1 < divisor < n:
        raise _NonunitError(divisor, "auxiliary step H")
    if divisor == n:
        divisor = gcd(r, n)
        if 1 < divisor < n:
            raise _NonunitError(divisor, "auxiliary step R")
        return _double(left, n, budget) if divisor == n else (1, 1, 0)
    hh = h * h % n
    hhh, uhh = h * hh % n, u1 * hh % n
    x = (r * r - hhh - 2 * uhh) % n
    return x, (r * (uhh - x) - s1 * hhh) % n, z1 * z2 * h % n


class AuxiliaryStream:
    """Reuse group work without changing the affine32 parameter permutation.

    Cache state is disposable, never checkpointed. A resumed owner rebuilds
    and charges it. A failed update does not overwrite the last valid state.
    """

    def __init__(self, n, seed):
        self.n, self.seed = n, seed
        key = int(digest([SAMPLING_VERSION, seed]), 16)
        self.step = ((key >> 32) | 1) % PARAMETER_CAPACITY
        self.steps = None
        self.index = self.parameter = self.current = None

    def point(self, index, budget):
        n = self.n
        parameter = parameter_for(self.seed, index)
        if self.steps is None:
            positive = auxiliary_point(n, self.step, budget)
            negative = auxiliary_point(
                n, PARAMETER_CAPACITY - self.step, budget
            )
            negative = negative[0], -negative[1] % n, negative[2]
            self.steps = positive, negative
        if self.index is None or index != self.index + 1:
            point = auxiliary_point(n, parameter, budget)
        else:
            wrapped = self.parameter + self.step > PARAMETER_CAPACITY
            point = auxiliary_add(
                self.current, self.steps[int(wrapped)], n, budget
            )
        self.index, self.parameter, self.current = index, parameter, point
        return point


def setup_package(n, parameter, budget, *, fast, auxiliary=None):
    """Return the same full package, using two inversions in the fast arm."""
    if not fast:
        return setup_suyama11(n, parameter, budget, _auxiliary=auxiliary)
    if (
        type(n) is not int
        or not 3 <= n < 2**MAX_INPUT_BITS
        or type(parameter) is not int
        or not 1 <= parameter <= PARAMETER_CAPACITY
    ):
        raise ValueError("Suyama-11 input or parameter exceeds finite domain")
    build = auxiliary_point if auxiliary is None else auxiliary
    try:
        for prime in (2, 3, 5, 7):
            _unit(prime, n, budget, "auxiliary bad reduction")
        x, y, z = build(n, parameter, budget)
        _unit(z, n, budget, "auxiliary infinity")
        budget.consume(32)
        zz = z * z % n
        if (y * y - x**3 - AUX_A * x * zz**2 - AUX_B * zz**3) % n:
            raise ArithmeticError("invalid auxiliary point")
        inverse_h = _inverse(x + 3 * zz, n, budget, "sigma denominator")
        sigma = (216 * zz * inverse_h - 1) % n
        r = 144 * y * z * inverse_h * inverse_h % n
        budget.consume(32)
        if (
            r * r
            - (3 * sigma**4 - 8 * sigma**3 - 46 * sigma**2 + 40 * sigma + 75)
        ) % n:
            raise ArithmeticError("invalid Suyama-11 quartic point")
        u, v = (sigma * sigma - 5) % n, 4 * sigma % n
        _units(
            (
                (u, "u"),
                (v, "v"),
                (r, "r"),
                (sigma - 1, "sigma-1"),
                (sigma + 5, "sigma+5"),
                (sigma * sigma + 5, "sigma²+5"),
            ),
            n,
            budget,
        )
        budget.consume(48)
        point = pow(u, 3, n), pow(v, 3, n)
        denominator = (sigma - 1) * (sigma + 5) * (sigma * sigma + 5) % n
        ia, iz, ix = batch_inverse(
            (16 * point[0] * v % n, point[1], 2 * r * sigma % n), n, budget
        )
        a24 = pow(v - u, 3, n) * (3 * u + v) * ia % n
        curve_a, curve_b = (4 * a24 - 2) % n, -4 * a24 % n
        _units(
            ((curve_a - 2, "singular A-2"), (curve_a + 2, "singular A+2")),
            n,
            budget,
        )
        xm = point[0] * iz % n
        ym = xm * denominator * ix % n
        budget.consume(24)
        if (curve_b * ym * ym - xm**3 - curve_a * xm * xm - xm) % n:
            raise ArithmeticError("chosen point is on the wrong curve/twist")
        package = CurvePackage(
            n,
            parameter,
            sigma,
            a24,
            curve_b,
            (xm, ym),
            point,
            digest([n, a24, curve_b, xm]),
        )
        return SetupOutcome("usable", package=package)
    except _NonunitError as error:
        factor = error.divisor if error.divisor < n else None
        return SetupOutcome(
            "factor" if factor else "retry", factor=factor, reason=error.name
        )
