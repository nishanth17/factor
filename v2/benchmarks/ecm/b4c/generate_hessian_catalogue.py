"""Regenerate the independent rational Hessian charts from a bounded census."""

import argparse
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

from ....ecm.curve_jkl import hessian_double, hessian_triple, verify
from ....ecm.curve_optimized_setup import AuxiliaryCurve, auxiliary_multiply
from ....ecm.reference_native import hessian_catalogue
from ....ecm.reference_native.hessian_followup import CATALOGUE_ID
from ....execution.budget import Budget
from ....execution.worker_contract import digest

PARAMETER_HEIGHT = 64
POINT_HEIGHT = 2048
OUTPUT = Path(hessian_catalogue.__file__)
# Every possible exponent of rational elliptic-curve torsion divides this
# lcm (Mazur). The search's cheaper six-point screen needs a stronger check.
TORSION_EXPONENT = 2520
GOOD_PRIMES = (10007, 10009, 10037, 10039, 10061, 10067, 10069, 10079)


def _points(a, d, height):
    # Set s=y+z and solve  (3s+d*x)*yz = a*x^3+s^3  for integer yz.
    # The resulting roots of t^2-s*t+yz must both meet the height bound.
    bound = height * height
    sums = tuple((s, s**3) for s in range(1 - height, 2 * height + 1))
    for x in range(1, height + 1):
        ax3 = a * x**3
        if ax3 > abs(d) * x * bound + 2 * bound * height:
            break
        dx = d * x
        for total, cube in sums:
            divisor = 3 * total + dx
            if divisor == 0:
                # A zero numerator as well would force a singular Hessian.
                continue
            product, remainder = divmod(ax3 + cube, divisor)
            square = total**2 - 4 * product
            if remainder or square < 0:
                continue
            root = isqrt(square)
            if root**2 != square or (total + root) & 1:
                continue
            y = (total - root) // 2
            z = total - y
            if 0 < z <= height and y and -height <= y <= height:
                yield (x, y, z)
            if z != y and 0 < y <= height and z <= height:
                yield (x, z, y)


def _passes_search_filter(point, a, d):
    for p in (1009, 1013):
        if a * d * (27 * a - d**3) % p == 0:
            continue
        doubled = hessian_double(point, a, d, p, fast=False)
        if not any(doubled):
            continue
        multiple = hessian_triple(doubled, a, pow(d, -1, p), p)
        if any(multiple):
            verify(multiple, a, d, p, "hessian")
            x, y, z = multiple
            if x or (y + z) % p:
                return True
    return False


def _translate(parameter, scale, coefficient, point):
    """Map a known rational point and the rational two-torsion root."""
    mu = Fraction(coefficient, 3 * scale)
    x, y, z = point
    first, second = Fraction(z, scale * x), Fraction(y, scale * x)
    discriminant = mu**3 - 1
    if not discriminant or not first + second + mu:
        raise ArithmeticError("singular Hessian or point at infinity")
    u = 12 * discriminant / (first + second + mu) - 9 * mu**2
    v = 3 * (u + 9 * mu**2) * (second - first)
    a, b = -27 * mu * (mu**3 + 8), 54 * (mu**6 - 20 * mu**3 - 8)
    root = 12 * discriminant / (2 * parameter + mu) - 9 * mu**2
    alpha, beta = 3 * root, 3 * root**2 + a
    shifted = u - root
    if (
        v * v != u**3 + a * u + b
        or root**3 + a * root + b
        or not beta
        or alpha**2 == 4 * beta
        or v * v != shifted * (shifted**2 + alpha * shifted + beta)
    ):
        raise ArithmeticError("invalid independent translated chart")
    return shifted, alpha, beta, a, b, u, v


def _certificate(chart, scalar):
    _, _, _, a, b, u, v = chart
    discriminant = 4 * a**3 + 27 * b**2
    for p in GOOD_PRIMES:
        if discriminant.numerator % p == 0 or any(
            value.denominator % p == 0 for value in (a, b, u, v)
        ):
            continue
        am, bm, um, vm = (
            value.numerator * pow(value.denominator, -1, p) % p
            for value in (a, b, u, v)
        )
        curve = AuxiliaryCurve(am, bm, (um, vm), "hessian-certificate", ())
        with Budget() as budget:
            if auxiliary_multiply(p, scalar, curve, budget)[2] != 0:
                return p
    return None


def generate():
    """Return the ordered nonsingular charts and verify rational nontorsion."""
    rows, seen_hessians = {}, set()
    for denominator in range(1, PARAMETER_HEIGHT + 1):
        for numerator in range(1, PARAMETER_HEIGHT + 1):
            if gcd(numerator, denominator) != 1 or numerator == denominator:
                continue
            t = Fraction(numerator, denominator)
            ratio = (2 * t**3 + 1) / t**2
            scale, d = ratio.denominator, ratio.numerator
            a = scale**3
            if (a, d) in seen_hessians:
                continue
            point = next(
                (
                    p
                    for p in _points(a, d, POINT_HEIGHT)
                    if gcd(*p) == 1 and _passes_search_filter(p, a, d)
                ),
                None,
            )
            if point is None:
                continue
            seen_hessians.add((a, d))
            chart = _translate(t, scale, d, point)
            _, _, _, short_a, short_b, _, _ = chart
            invariant = (
                1728 * 4 * short_a**3 / (4 * short_a**3 + 27 * short_b**2)
            )
            if invariant not in rows:
                if not _certificate(chart, TORSION_EXPONENT):
                    raise ArithmeticError("missing rational nontorsion proof")
                rows[invariant] = tuple(
                    (v.numerator, v.denominator) for v in chart
                )
    return tuple(rows.values())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    rows = generate()
    if len(rows) != 27 or digest(rows) != CATALOGUE_ID:
        raise ArithmeticError("the established Hessian census changed")
    if options.check:
        if rows != hessian_catalogue.CHARTS:
            raise ArithmeticError("the packaged Hessian charts differ")
    else:
        lines = [
            '"""Independent translated Hessian charts.',
            "",
            "Generated by benchmarks.ecm.b4c.generate_hessian_catalogue.",
            '"""',
            "",
            "CHARTS = (",
        ]
        for row in rows:
            lines.append("    (")
            lines.extend(f"        {pair}," for pair in row)
            lines.append("    ),")
        OUTPUT.write_text("\n".join([*lines, ")", ""]))
    print(f"Verified {len(rows)} independent Hessian charts")


if __name__ == "__main__":
    main()
