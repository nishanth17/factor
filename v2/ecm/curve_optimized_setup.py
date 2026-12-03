"""Checked, opt-in curve-package setup and auxiliary preparation for the v4
package.
"""

from dataclasses import dataclass
from math import gcd

from . import curve_edwards
from .curve_families import (
    AUX_A,
    AUX_B,
    GENERATOR,
    MAX_INPUT_BITS,
    PARAMETER_CAPACITY,
    SAMPLING_VERSION,
    CurvePackage,
    SetupOutcome,
    _NonunitError,
    _unit,
    _units,
    digest,
)


@dataclass(frozen=True)
class AuxiliaryCurve:
    a: int
    b: int
    generator: tuple
    sampling: str
    bad_primes: tuple


SUYAMA = AuxiliaryCurve(
    AUX_A, AUX_B, GENERATOR, SAMPLING_VERSION, (2, 3, 5, 7)
)
GKL = AuxiliaryCurve(-756, 4320, (42, 216), "gkl4-affine32-v1", (2, 3))


def inverse(value, n, budget, *, first=True, known_unit=False):
    """Reserve inversion first; recover the exact nonunit on failure."""
    if not first and not known_unit:
        value = _unit(value, n, budget, "inverse denominator")
    budget.consume(n.bit_length() + int(first and not known_unit))
    try:
        return pow(value, -1, n)
    except ValueError:
        divisor = gcd(value, n)
        if known_unit or divisor == 1:
            raise ArithmeticError("invalid internal unit certificate")
        raise _NonunitError(divisor, "inverse denominator") from None


def invert_batch(values, n, budget, *, first=True):
    """Check components before inverting their known-unit product."""
    _units(tuple((v, "batch denominator") for v in values), n, budget)
    budget.consume(3 * len(values))
    prefixes, product = [], 1
    for value in values:
        prefixes.append(product)
        product = product * value % n
    reciprocal = inverse(product, n, budget, first=first, known_unit=first)
    result = [0] * len(values)
    for index in range(len(values) - 1, -1, -1):
        result[index] = reciprocal * prefixes[index] % n
        reciprocal = reciprocal * values[index] % n
    return result


def auxiliary_double(point, n, curve, budget):
    budget.consume(32)
    x, y, z = point
    if z == 0:
        return point
    divisor = gcd(y, n)
    if 1 < divisor < n:
        raise _NonunitError(divisor, "auxiliary doubling Y")
    if divisor == n:
        divisor = gcd(x, n)
        if 1 < divisor < n:
            raise _NonunitError(divisor, "auxiliary saturated X")
        return 1, 1, 0
    yy = y * y % n
    s = 4 * x * yy % n
    m = (3 * x * x + curve.a * pow(z, 4, n)) % n
    result_x = (m * m - 2 * s) % n
    return result_x, (m * (s - result_x) - 8 * yy * yy) % n, 2 * y * z % n


def auxiliary_add(left, right, n, curve, budget, *, powers=None, mixed=False):
    """Jacobian addition with optional certified fixed-addend Z powers."""
    budget.consume(64)
    x1, y1, z1 = left
    x2, y2, z2 = right
    if z1 == 0:
        return right
    if z2 == 0:
        return left
    z1s = z1 * z1 % n
    if mixed:
        if z2 != 1:
            raise ArithmeticError("invalid normalized auxiliary step")
        z2s = z2c = 1
    elif powers is None:
        z2s = z2 * z2 % n
        z2c = z2 * z2s % n
    else:
        z2s, z2c = powers
    u1, u2 = x1 if mixed else x1 * z2s % n, x2 * z1s % n
    s1, s2 = y1 if mixed else y1 * z2c % n, y2 * z1 * z1s % n
    h, r = (u2 - u1) % n, (s2 - s1) % n
    divisor = gcd(h, n)
    if 1 < divisor < n:
        raise _NonunitError(divisor, "auxiliary step H")
    if divisor == n:
        divisor = gcd(r, n)
        if 1 < divisor < n:
            raise _NonunitError(divisor, "auxiliary step R")
        return (
            auxiliary_double(left, n, curve, budget)
            if divisor == n
            else (1, 1, 0)
        )
    hh = h * h % n
    hhh, uhh = h * hh % n, u1 * hh % n
    x = (r * r - hhh - 2 * uhh) % n
    return (
        x,
        (r * (uhh - x) - s1 * hhh) % n,
        z1 * h % n if mixed else z1 * z2 * h % n,
    )


def auxiliary_multiply(n, parameter, curve, budget):
    if type(parameter) is not int or not 1 <= parameter <= PARAMETER_CAPACITY:
        raise ValueError(
            "auxiliary scalar exceeds the finite parameter stream"
        )
    point, base = (1, 1, 0), (*curve.generator, 1)
    for bit in bin(parameter)[2:]:
        point = auxiliary_double(point, n, curve, budget)
        if bit == "1":
            point = auxiliary_add(point, base, n, curve, budget, mixed=True)
    return point


class AuxiliaryStream:
    """Bounded steps; only a successful update replaces the point."""

    def __init__(self, n, seed, curve, config):
        self.n, self.seed, self.curve, self.config = n, seed, curve, config
        key = int(digest([curve.sampling, seed]), 16)
        self.offset = key % PARAMETER_CAPACITY
        self.step = ((key >> 32) | 1) % PARAMETER_CAPACITY
        self.steps = [None, None]
        self.index = self.current = self.previous_parameter = None

    def parameter(self, index):
        if type(index) is not int or not 0 <= index < PARAMETER_CAPACITY:
            raise ValueError("parameter family exhausted")
        offset, step = self.offset, self.step
        if not self.config.reuse_parameter_map:
            key = int(digest([self.curve.sampling, self.seed]), 16)
            offset, step = key % PARAMETER_CAPACITY, (key >> 32) | 1
        return 1 + (offset + step * index) % PARAMETER_CAPACITY

    def _steps(self, indexes, budget):
        pending = []
        for index in indexes:
            if self.steps[index] is not None:
                continue
            scalar = (
                self.step if index == 0 else PARAMETER_CAPACITY - self.step
            )
            point = auxiliary_multiply(self.n, scalar, self.curve, budget)
            if index:
                point = point[0], -point[1] % self.n, point[2]
            pending.append((index, point))
        if self.config.normalize_auxiliary and pending:
            reciprocals = invert_batch(
                tuple(point[2] for _, point in pending),
                self.n,
                budget,
                first=self.config.inverse_first,
            )
            budget.consume(5 * len(pending))
            pending = [
                (
                    index,
                    (x * iz * iz % self.n, y * pow(iz, 3, self.n) % self.n, 1),
                )
                for (index, (x, y, _)), iz in zip(pending, reciprocals)
            ]
        budget.consume(
            2 * len(pending) if self.config.cache_auxiliary_terms else 0
        )
        for index, point in pending:
            powers = None
            if self.config.cache_auxiliary_terms:
                z2 = point[2] * point[2] % self.n
                powers = (z2, point[2] * z2 % self.n)
            self.steps[index] = point, powers

    def point(self, index, budget):
        parameter = self.parameter(index)
        if not self.config.auxiliary_reuse:
            return auxiliary_multiply(self.n, parameter, self.curve, budget)
        if not self.config.lazy_auxiliary:
            self._steps((0, 1), budget)
        if self.index is None or index != self.index + 1:
            point = auxiliary_multiply(self.n, parameter, self.curve, budget)
        else:
            wrapped = int(
                self.previous_parameter + self.step > PARAMETER_CAPACITY
            )
            self._steps((wrapped,), budget)
            step, powers = self.steps[wrapped]
            point = auxiliary_add(
                self.current,
                step,
                self.n,
                self.curve,
                budget,
                powers=powers if self.config.cache_auxiliary_terms else None,
                mixed=self.config.normalize_auxiliary,
            )
        self.index, self.previous_parameter, self.current = (
            index,
            parameter,
            point,
        )
        return point


def _package(n, parameter, parameter_value, a24, xm, ym, budget):
    a, b = (4 * a24 - 2) % n, -4 * a24 % n
    _units(((a - 2, "singular A-2"), (a + 2, "singular A+2")), n, budget)
    budget.consume(24)
    if (b * ym * ym - xm**3 - a * xm * xm - xm) % n:
        raise ArithmeticError("chosen point is on the wrong curve/twist")
    return CurvePackage(
        n,
        parameter,
        parameter_value,
        a24,
        b,
        (xm, ym),
        (xm, 1),
        digest([n, a24, b, xm]),
    )


def setup(n, index, stream, config, budget):
    """Return a checked package and optional prepared Edwards coefficient."""
    if type(n) is not int or not 3 <= n < 2**MAX_INPUT_BITS:
        raise ValueError("setup exceeds the CURVE_FAMILY integer domain")
    parameter = stream.parameter(index)
    try:
        for prime in stream.curve.bad_primes:
            _unit(prime, n, budget, "auxiliary bad reduction")
        x, y, z = stream.point(index, budget)
        _unit(z, n, budget, "auxiliary infinity")
        budget.consume(32)
        zz = z * z % n
        if (
            y * y - x**3 - stream.curve.a * x * zz**2 - stream.curve.b * zz**3
        ) % n:
            raise ArithmeticError("invalid auxiliary point")
        if config.family == "gkl4":
            package, d = _gkl(n, parameter, (x, y, z), config, budget)
        else:
            package, d = _suyama(n, parameter, (x, y, z), config, budget)
        return SetupOutcome("usable", package=package), d
    except _NonunitError as error:
        factor = error.divisor if error.divisor < n else None
        return SetupOutcome(
            "factor" if factor else "retry", factor=factor, reason=error.name
        ), None


def _suyama(n, parameter, point, config, budget):
    x, y, z = point
    zz = z * z % n
    ih = inverse(x + 3 * zz, n, budget, first=config.inverse_first)
    sigma = (216 * zz * ih - 1) % n
    r = 144 * y * z * ih * ih % n
    budget.consume(32)
    if (
        r * r - (3 * sigma**4 - 8 * sigma**3 - 46 * sigma**2 + 40 * sigma + 75)
    ) % n:
        raise ArithmeticError("invalid Suyama-11 quartic point")
    u, v = (sigma * sigma - 5) % n, 4 * sigma % n
    _units(
        tuple(
            (value, "Suyama denominator")
            for value in (u, v, r, sigma - 1, sigma + 5, sigma * sigma + 5)
        ),
        n,
        budget,
    )
    budget.consume(56)
    xz = pow(u, 3, n), pow(v, 3, n)
    alpha = pow(v - u, 3, n) * (3 * u + v) % n
    beta = 16 * xz[0] * v % n
    denominators = (beta, xz[1], 2 * r * sigma % n)
    if config.fused_setup:
        denominators += (alpha,)
    inverses = invert_batch(
        denominators, n, budget, first=config.inverse_first
    )
    ia, iz, ix = inverses[:3]
    a24 = alpha * ia % n
    xm = xz[0] * iz % n
    ym = xm * (sigma - 1) * (sigma + 5) * (sigma * sigma + 5) * ix % n
    package = _package(n, parameter, sigma, a24, xm, ym, budget)
    d = (beta * inverses[3] - 1) % n if config.fused_setup else None
    return package, d


def _gkl(n, parameter, point, config, budget):
    # GKL Theorem 3.5 / Corollary 3.6, family (iv), j=4. The short
    # auxiliary model is v²=u³-756u+4320, with base (42,216).
    x, y, z = point
    iz = inverse(z, n, budget, first=config.inverse_first)
    budget.consume(64)
    u, v = x * iz * iz % n, y * pow(iz, 3, n) % n
    t = (
        12
        * (u + 12)
        * inverse(v - 108, n, budget, first=config.inverse_first)
        % n
    )
    t2, t3 = t * t % n, pow(t, 3, n)
    t4, t5, t6 = t2 * t2 % n, t2 * t3 % n, t3 * t3 % n
    ie, ix, iy = invert_batch(
        (
            (t2 - 4) % n,
            (t4 + 6 * t3 + 12 * t2 + 16 * t) % n,
            (t6 + 6 * t5 + 10 * t4 + 16 * t3 + 48 * t2 + 64 * t) % n,
        ),
        n,
        budget,
        first=config.inverse_first,
    )
    e = (t2 + 4 * t) * ie % n
    d = -pow(e, 4, n) % n
    xe = (2 * t3 + 2 * t2 - 8 * t - 8) * ix % n
    ye = (t6 + 6 * t5 + 10 * t4 - 16 * t3 - 48 * t2 - 32 * t - 32) * iy % n
    _units(((d, "Edwards d"),), n, budget)
    if (-xe * xe + ye * ye - 1 - d * xe * xe * ye * ye) % n:
        raise ArithmeticError("invalid GKL full point")
    ia, iz, ix = invert_batch(
        (1 + d, 1 - ye, xe), n, budget, first=config.inverse_first
    )
    xm = (1 + ye) * iz % n
    package = _package(n, parameter, t, ia, xm, xm * ix % n, budget)
    return package, d if config.fused_setup else None


def edwards_point(package, d, budget, *, inverse_first):
    n, (x, y) = package.n, package.affine
    budget.consume(18)
    z = y * (x + 1) % n
    _unit(z, n, budget, "Edwards initial chart")
    if d is None:
        d = (inverse(package.a24, n, budget, first=inverse_first) - 1) % n
    if package.a24 * (d + 1) % n != 1:
        raise ArithmeticError("invalid prepared Edwards coefficient")
    point = x * (x + 1) % n, y * (x - 1) % n, z, x * (x - 1) % n
    curve_edwards.verify(point, d, n)
    return point, d
