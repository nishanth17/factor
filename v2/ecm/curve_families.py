"""Opt-in Suyama-11 construction; no production routing or fallback family.

Mathematical sources: Starfish on Strike, Theorem 5.4 (2010), and Finding
ECM-friendly curves through a study of Galois properties, section 3.5.1.
The auxiliary model matches CADO's documented Z6 parameterization. This is
an independent implementation of the equations, not copied upstream code.
"""

import hashlib
import json
from dataclasses import dataclass
from math import gcd

from ..common.utils import require_integer

FAMILY_VERSION = "suyama11-montgomery-v1"
SAMPLING_VERSION = "sha256-affine32-v1"
PARAMETER_CAPACITY = 2**32
MAX_INPUT_BITS = 384
AUX_A = -9747
AUX_B = 285714
GENERATOR = (15, 378)


@dataclass(frozen=True)
class CurvePackage:
    """A verified full point on B*y²=x³+A*x²+x, with a24=(A+2)/4."""

    n: int
    parameter: int
    sigma: int
    a24: int
    curve_b: int
    affine: tuple
    point: tuple
    search_key: str


@dataclass(frozen=True)
class SetupOutcome:
    """Usable package, proper divisor, or counted unusable parameter."""

    status: str
    package: CurvePackage | None = None
    factor: int | None = None
    reason: str = ""


class _NonunitError(Exception):
    def __init__(self, divisor, name):
        self.divisor, self.name = divisor, name


def digest(values):
    """Stable exact-integer identity; no platform RNG or float encoding."""
    encoded = json.dumps(values, separators=(",", ":"), sort_keys=True)
    return hashlib.sha256(encoded.encode("ascii")).hexdigest()


def parameter_for(seed, attempt):
    """Permute a finite parameter domain; reduced curves may still repeat."""
    require_integer(seed, "seed", 0)
    require_integer(attempt, "attempt", 0)
    if seed >= 2**256:
        raise ValueError("seed exceeds 256 bits")
    if attempt >= PARAMETER_CAPACITY:
        raise ValueError("parameter family exhausted")
    key = int(digest([SAMPLING_VERSION, seed]), 16)
    offset, step = key % PARAMETER_CAPACITY, (key >> 32) | 1
    return 1 + (offset + step * attempt) % PARAMETER_CAPACITY


def _unit(value, n, budget, name):
    budget.consume(1)
    divisor = gcd(value, n)
    if divisor != 1:
        raise _NonunitError(divisor, name)
    return value % n


def _units(values, n, budget):
    """Inspect components before declaring a saturated condition a retry."""
    saturated = None
    for value, name in values:
        budget.consume(1)
        divisor = gcd(value, n)
        if 1 < divisor < n:
            raise _NonunitError(divisor, name)
        if divisor == n:
            saturated = name
    if saturated is not None:
        raise _NonunitError(n, saturated)


def _inverse(value, n, budget, name):
    value = _unit(value, n, budget, name)
    budget.consume(n.bit_length())
    return pow(value, -1, n)


def _double(point, n, budget):
    """Jacobian doubling with unit Z; Y=0 is the order-two exception."""
    budget.consume(32)
    x, y, z = point
    if z == 0:
        return point
    divisor = gcd(y, n)
    if 1 < divisor < n:
        raise _NonunitError(divisor, "auxiliary doubling Y")
    if divisor == n:
        coordinate_factor = gcd(x, n)
        if 1 < coordinate_factor < n:
            raise _NonunitError(coordinate_factor, "auxiliary saturated X")
        return 1, 1, 0
    yy = y * y % n
    s = 4 * x * yy % n
    m = (3 * x * x + AUX_A * pow(z, 4, n)) % n
    new_x = (m * m - 2 * s) % n
    return new_x, (m * (s - new_x) - 8 * yy * yy) % n, 2 * y * z % n


def _add_generator(point, n, budget):
    """Mixed addition with checked exceptional reductions."""
    budget.consume(48)
    x, y, z = point
    if z == 0:
        return GENERATOR[0] % n, GENERATOR[1] % n, 1
    zz = z * z % n
    h = (GENERATOR[0] * zz - x) % n
    r = (GENERATOR[1] * z * zz - y) % n
    divisor = gcd(h, n)
    if 1 < divisor < n:
        raise _NonunitError(divisor, "auxiliary addition H")
    if divisor == n:
        divisor = gcd(r, n)
        if 1 < divisor < n:
            raise _NonunitError(divisor, "auxiliary addition R")
        return _double(point, n, budget) if divisor == n else (1, 1, 0)
    hh = h * h % n
    hhh, xhh = h * hh % n, x * hh % n
    new_x = (r * r - hhh - 2 * xhh) % n
    return new_x, (r * (xhh - new_x) - y * hhh) % n, z * h % n


def auxiliary_point(n, parameter, budget):
    """Return [parameter]G in Jacobian coordinates, reserving each action."""
    if (
        type(n) is not int
        or not 3 <= n < 2**MAX_INPUT_BITS
        or type(parameter) is not int
        or not 1 <= parameter <= PARAMETER_CAPACITY
    ):
        raise ValueError("auxiliary input exceeds finite domain")
    point = (1, 1, 0)
    for bit in bin(parameter)[2:]:
        point = _double(point, n, budget)
        if bit == "1":
            point = _add_generator(point, n, budget)
    return point


def setup_suyama11(n, parameter, budget, *, _auxiliary=None):
    """Construct and verify the intended twist and chosen point.

    Budget exhaustion propagates with all previous charges retained. A retry
    is never silently replaced by a curve from a different distribution.
    """
    require_integer(n, "n", 3)
    require_integer(parameter, "parameter", 1)
    if type(n) is not int or type(parameter) is not int:
        raise TypeError("CURVE_FAMILY v1 supports python-int only")
    if n.bit_length() > MAX_INPUT_BITS or parameter > PARAMETER_CAPACITY:
        raise ValueError("Suyama-11 input or parameter exceeds finite domain")
    try:
        # Discriminant = 16*(45*144*189)^2; inspect its prime divisors
        # separately so a composite supported entirely on them can split.
        for prime in (2, 3, 5, 7):
            _unit(prime, n, budget, "auxiliary bad reduction")
        build = auxiliary_point if _auxiliary is None else _auxiliary
        x, y, z = build(n, parameter, budget)
        inverse_z = _inverse(z, n, budget, "auxiliary infinity")
        budget.consume(12)
        p = x * inverse_z**2 % n
        q = y * pow(inverse_z, 3, n) % n
        if (q * q - p**3 - AUX_A * p - AUX_B) % n:
            raise ArithmeticError("invalid auxiliary point")
        inverse = _inverse(p + 3, n, budget, "sigma denominator")
        budget.consume(32)
        sigma = (216 * inverse - 1) % n
        r = 144 * q * inverse * inverse % n
        if (
            r * r
            - (3 * sigma**4 - 8 * sigma**3 - 46 * sigma**2 + 40 * sigma + 75)
        ) % n:
            raise ArithmeticError("invalid Suyama-11 quartic point")
        u, v = (sigma * sigma - 5) % n, 4 * sigma % n
        # Individual guards preserve factors hidden by a saturated product.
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
        budget.consume(24)
        point = pow(u, 3, n), pow(v, 3, n)
        inverse = _inverse(16 * point[0] * v, n, budget, "a24 denominator")
        budget.consume(24)
        a24 = pow(v - u, 3, n) * (3 * u + v) * inverse % n
        curve_a, curve_b = (4 * a24 - 2) % n, -4 * a24 % n
        for value in (curve_a - 2, curve_a + 2):
            _unit(value, n, budget, "singular curve")
        denominator = (sigma - 1) * (sigma + 5) * (sigma * sigma + 5)
        xe = (
            2
            * r
            * sigma
            * _inverse(denominator, n, budget, "Edwards x denominator")
        ) % n
        xm = point[0] * _inverse(point[1], n, budget, "Montgomery Z") % n
        ym = xm * _inverse(xe, n, budget, "Edwards x") % n
        budget.consume(24)
        if (curve_b * ym * ym - xm**3 - curve_a * xm * xm - xm) % n:
            raise ArithmeticError("chosen point is on the wrong curve/twist")
        key = digest([n, a24, curve_b, xm])
        package = CurvePackage(
            n, parameter, sigma, a24, curve_b, (xm, ym), point, key
        )
        return SetupOutcome("usable", package=package)
    except _NonunitError as result:
        factor = result.divisor if result.divisor < n else None
        return SetupOutcome(
            "factor" if factor else "retry", factor=factor, reason=result.name
        )
