"""Tiny affine oracles, deliberately independent of production formulas.

For correctness fixtures only: division is in a prime field, multiplication
uses repeated addition, and exhaustive counting is restricted to tiny fields.
No production search imports this module.
"""


def add(left, right, p, a2=0, a4=0):
    """Group law on y²=x³+a2*x²+a4*x+a6; None denotes infinity."""
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and (y + v) % p == 0:
        return None
    if left == right:
        slope = (3 * x * x + 2 * a2 * x + a4) * pow(2 * y, -1, p) % p
    else:
        slope = (v - y) * pow(u - x, -1, p) % p
    new_x = (slope * slope - a2 - x - u) % p
    return new_x, (slope * (x - new_x) - y) % p


def multiply(k, point, p, a2=0, a4=0):
    """Use linear affine addition, independently of the candidate."""
    if k < 0 or k > 100_000:
        raise ValueError("oracle scalar outside tiny-test domain")
    result = None
    for _ in range(k):
        result = add(result, point, p, a2, a4)
    return result


def montgomery_point(package, p):
    """Map the full point to an ordinary long Weierstrass equation."""
    b = package.curve_b % p
    x, y = package.affine
    point = b * x % p, b * b * y % p
    a2 = (4 * package.a24 - 2) * b % p
    a4 = b * b % p
    return point, a2, a4


def group_order(p, a2, a4, a6=0):
    """Count a tiny complete field, including identity."""
    if p > 199:
        raise ValueError("order census restricted to p <= 199")
    squares = [y * y % p for y in range(p)]
    return 1 + sum(
        squares.count((x**3 + a2 * x * x + a4 * x + a6) % p) for x in range(p)
    )


def point_order(point, p, a2, a4, group_size):
    current = None
    for order in range(1, group_size + 1):
        current = add(current, point, p, a2, a4)
        if current is None:
            return order
    raise AssertionError("point order does not divide group order")
