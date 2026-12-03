"""Bounded a=-1 extended Edwards stage-one arithmetic for curve-package only.

Independently implemented HWCD 2008 addition (3.1) and doubling (3.3):
https://www.hyperelliptic.org/EFD/g1p/auto-twisted-extended-1.html No
completeness assumption is made about unknown prime factors. Every output
scale is retained for one bounded chunk and checked before accepting its
map.
"""

from math import gcd

from .curve_families import _inverse, _unit

MAX_SCALAR_BITS = 16 * 18


def from_package(package, budget):
    """Map the verified full Montgomery point; XY=ZT, -X²+Y²=Z²+dT²."""
    n = package.n
    x, y = package.affine
    budget.consume(16)
    z = y * (x + 1) % n
    _unit(z, n, budget, "Edwards initial chart")
    d = (_inverse(package.a24, n, budget, "Edwards d") - 1) % n
    point = x * (x + 1) % n, y * (x - 1) % n, z, x * (x - 1) % n
    verify(point, d, n)
    return point, d


def verify(point, d, n):
    """Check both extended equations; this alone is not a unit-scale proof."""
    x, y, z, t = point
    if (x * y - z * t) % n or (-x * x + y * y - z * z - d * t * t) % n:
        raise ArithmeticError("invalid extended Edwards point")


def add(left, right, d, n):
    """HWCD add-2008-hwcd-3, including equal/inverse points when defined."""
    x1, y1, z1, t1 = left
    x2, y2, z2, t2 = right
    a = (y1 - x1) * (y2 - x2) % n
    b = (y1 + x1) * (y2 + x2) % n
    c, dd = 2 * d * t1 * t2 % n, 2 * z1 * z2 % n
    e, f, g, h = (b - a) % n, (dd - c) % n, (dd + c) % n, (b + a) % n
    return e * f % n, g * h % n, f * g % n, e * h % n


def double(point, n):
    """HWCD dbl-2008-hwcd with a=-1; callers check the resulting scale."""
    x, y, z, _ = point
    a, b, c = x * x % n, y * y % n, 2 * z * z % n
    e = ((x + y) ** 2 - a - b) % n
    g = (b - a) % n
    f, h = (g - c) % n, (-a - b) % n
    return e * f % n, g * h % n, f * g % n, e * h % n


def signed_digits(scalar, width):
    """Finite width-2/4 NAF, checked against the exact integer scalar."""
    if type(scalar) is not int or not 1 <= scalar < 2**MAX_SCALAR_BITS:
        raise ValueError("scalar exceeds the sixteen-prime CURVE_FAMILY chunk")
    if type(width) is not int or width not in (2, 4):
        raise ValueError("unsupported signed width")
    current, digits = scalar, []
    while current:
        digit = 0
        if current & 1:
            digit = current % (1 << width)
            if digit >= 1 << (width - 1):
                digit -= 1 << width
            current -= digit
        digits.append(digit)
        current //= 2
    if sum(digit << i for i, digit in enumerate(digits)) != scalar:
        raise ArithmeticError("invalid signed scalar action")
    return tuple(digits)


def multiply(point, scalar, d, n, width, budget):
    """Return (point, factor, exceptional), with bounded table and guards."""
    budget.consume(4 * scalar.bit_length() + 16)
    digits = signed_digits(scalar, width)
    # The entire kernel has <=288 scalar bits and <=384 modulus bits. Reserve
    # it once; polling clocks inside every field operation defeats this arm.
    actions = len(digits) + sum(digit != 0 for digit in digits)
    budget.consume(32 * (actions + (4 if width == 4 else 0)))
    guards = [point[2]]
    table = [point]
    if width == 4:
        twice = double(point, n)
        guards.append(twice[2])
        for _ in range(3):
            table.append(add(table[-1], twice, d, n))
            guards.append(table[-1][2])
    result = (0, 1, 1, 0)
    for digit in reversed(digits):
        result = double(result, n)
        guards.append(result[2])
        if digit:
            selected = table[(abs(digit) - 1) // 2]
            if digit < 0:
                x, y, z, t = selected
                selected = -x % n, y, z, -t % n
            result = add(result, selected, d, n)
            guards.append(result[2])
    budget.consume(len(guards) + 1)
    product = 1
    for value in guards:
        product = product * value % n
    divisor = gcd(product, n)
    if 1 < divisor < n:
        return None, divisor, True
    if divisor == n:
        # A globally zero scale must not conceal a different proper gcd.
        for value in guards:
            budget.consume(1)
            divisor = gcd(value, n)
            if 1 < divisor < n:
                return None, divisor, True
        return None, None, True
    budget.consume(16)
    verify(result, d, n)
    return result, None, False


def to_montgomery(point, n, budget):
    """Map (X:Y:Z:T) to (Z+Y:Z-Y), checking both chart components."""
    budget.consume(8)
    _, y, z, _ = point
    mapped = (z + y) % n, (z - y) % n
    for value in mapped:
        divisor = gcd(value, n)
        if 1 < divisor < n:
            return None, divisor
    return (mapped if gcd(mapped[1], n) == 1 else None), None
