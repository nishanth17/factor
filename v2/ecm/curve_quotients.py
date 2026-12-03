"""Experimental quotient and Cd Kummer packages with checked full-point maps.

Sources: arXiv:2606.20831v1, equations 11-14; arXiv:2608.01675v5,
Theorem 5.4 and Chapter 8. Operation counts are not performance evidence.
"""

from math import gcd

from .curve_families import (
    CurvePackage,
    SetupOutcome,
    _NonunitError,
    _unit,
    _units,
    digest,
)
from .curve_optimized_kernels import (
    POLL_ACTIONS,
    Guards,
    KernelResult,
    _ExceptionalError,
    _FactorFoundError,
)
from .curve_optimized_setup import AuxiliaryCurve, inverse, invert_batch

CD_STREAM = AuxiliaryCurve(0, 0, (0, 0), "cd-rational-affine32-v1", (2,))


def quotient_package(package, point, d, budget, *, inverse_first=True):
    """Map a=-1 Edwards to B'=d, A'=2+4/d, U=1/(d*x²*y²).

    V=(-x²-y²)/(d²*x³*y³) satisfies d*V²=U³+(2+4/d)*U²+U.
    This is a degree-four quotient, not the original point's birational map.
    Its x-only differential identities therefore use the quotient curve.
    """
    n = package.n
    x, y, z, t = point
    budget.consume(32)
    t2, z2 = t * t % n, z * z % n
    iu, iv, iz, id_ = invert_batch(
        (d * t2 % n, d * d * t2 * t % n, z2, d), n, budget, first=inverse_first
    )
    u = z2 * iu % n
    v = z * (-x * x - y * y) * iv % n
    a24 = (1 + id_) % n
    a = (4 * a24 - 2) % n
    _units(((a - 2, "quotient A-2"), (a + 2, "quotient A+2")), n, budget)
    if (d * v * v - u**3 - a * u * u - u) % n:
        raise ArithmeticError("invalid quotient full-point map")
    mapped = CurvePackage(
        n,
        package.parameter,
        package.sigma,
        a24,
        d,
        (u, v),
        (u, 1),
        digest([n, a24, d, u]),
    )
    w0 = d * t2 * iz % n
    if u * w0 % n != 1:
        raise ArithmeticError("quotient coordinate mismatch")
    return mapped, (w0, 1), -id_ % n


def setup_cd(n, parameter, budget, *, inverse_first=True):
    """Explicit experimental stream u=k,v=k+1; no torsion/yield ranking."""
    try:
        _unit(2, n, budget, "Cd characteristic")
        budget.consume(32)
        u, v = parameter % n, (parameter + 1) % n
        d = u * (u + 1) * v * (v + 1) % n
        _units(((d, "Cd d"), (1 - 16 * d, "Cd discriminant")), n, budget)
        iu, beta = invert_batch(
            (u, 16 * d % n), n, budget, first=inverse_first
        )
        xm = (u + 1) * iu % n
        ym = 2 * (2 * v + 1) * xm % n
        a = (4 * beta - 2) % n
        if (beta * ym * ym - xm**3 - a * xm * xm - xm) % n:
            raise ArithmeticError("invalid Cd Montgomery full point")
        package = CurvePackage(
            n,
            parameter,
            d,
            beta,
            beta,
            (xm, ym),
            ((u + 1) % n, u),
            digest([n, beta, beta, xm]),
        )
        return SetupOutcome("usable", package=package)
    except _NonunitError as error:
        factor = error.divisor if error.divisor < n else None
        return SetupOutcome(
            "factor" if factor else "retry", factor=factor, reason=error.name
        )


def quotient_step(
    left, right, difference, coefficient, n, *, formula="standard", root=None
):
    """One w-coordinate differential double/add; coefficient is a/d."""
    w1, z1 = left
    w2, z2 = right
    ap, am = (w1 + z1) % n, (w1 - z1) % n
    bp, bm = (w2 + z2) % n, (w2 - z2) % n
    c, d = ap * bm % n, am * bp % n
    aa, bb = ap * ap % n, am * am % n
    e = (aa - bb) % n
    if formula == "standard":
        doubled = e * (aa - coefficient * e) % n, aa * bb % n
    elif formula == "squares":
        a4, ecm, ee = aa * aa % n, bb * bb % n, e * e % n
        f = (a4 + ecm - ee) % n
        doubled = (2 * (a4 - coefficient * ee) - f) % n, f
    elif formula == "sqrt":
        # A caller must supply and certify this root. Never infer residuosity
        # from a Jacobi symbol or take an unknown-composite square root.
        if (
            root is None
            or gcd(root, n) != 1
            or coefficient * (1 - root * root) % n != 1
        ):
            raise ValueError("missing certified quotient root")
        h1, h2 = pow(root * aa + bb, 2, n), pow(root * aa - bb, 2, n)
        g, k = (h1 + h2) % n, (h1 - h2) % n
        s, t = k * pow(root, -1, n) % n, root * k % n
        doubled = (2 * g - s - t) % n, (t - s) % n
    else:
        raise ValueError("unknown differential formula")
    wd, zd = difference
    added_w = pow(c - d, 2, n)
    added = (
        (added_w if zd == 1 else zd * added_w % n),
        wd * pow(c + d, 2, n) % n,
    )
    return doubled, added


def _cd_double(point, coefficient, n, *, native):
    x, z = point
    aa = (x + z) ** 2 % n
    if native and (x - z) % n == 1:
        e = (aa - 1) % n
        return aa, e * (1 + coefficient * e) % n
    bb = (x - z) ** 2 % n
    e = (aa - bb) % n
    return aa * bb % n, e * (bb + coefficient * e) % n


def _cd_step(left, right, difference, coefficient, n):
    x1, z1 = left
    x2, z2 = right
    xd, zd = difference
    c, d = (x1 + z1) * (x2 - z2) % n, (x1 - z1) * (x2 + z2) % n
    added_x = pow(c + d, 2, n)
    added = (
        (added_x if zd == 1 else zd * added_x % n),
        xd * pow(c - d, 2, n) % n,
    )
    return _cd_double(left, coefficient, n, native=False), added


def multiply(point, plan, coefficient, n, config, budget):
    """Binary Kummer action with bounded guard blocks and ordinary recovery."""
    if config.backend == "gmpy2":
        import gmpy2

        budget.consume(4)
        n, coefficient = gmpy2.mpz(n), gmpy2.mpz(coefficient)
        point = tuple(gmpy2.mpz(value) for value in point)
    guards = Guards(n, budget)
    budget.consume(40 * plan.actions + 64)
    try:
        is_cd = config.stage_one_model == "cd"
        if config.normalize_difference and point[1] != 1:
            iz = inverse(point[1], n, budget, first=config.inverse_first)
            budget.consume(1)
            point = point[0] * iz % n, 1
        guards.add(point[0])
        guards.add(point[1])
        left = point
        if plan.operations:
            if is_cd:
                right = _cd_double(
                    point, coefficient, n, native=config.native_first_double
                )
            else:
                right, _ = quotient_step(
                    point,
                    point,
                    point,
                    coefficient,
                    n,
                    formula=config.differential_formula,
                )
            guards.add(right[0])
            guards.add(right[1])
            for index, bit in enumerate(plan.operations):
                if index % POLL_ACTIONS == 0:
                    budget.consume(0)
                first, second = (right, left) if bit else (left, right)
                if is_cd:
                    doubled, added = _cd_step(
                        first, second, point, coefficient, n
                    )
                else:
                    doubled, added = quotient_step(
                        first,
                        second,
                        point,
                        coefficient,
                        n,
                        formula=config.differential_formula,
                    )
                left, right = (added, doubled) if bit else (doubled, added)
                for value in (*left, *right):
                    guards.add(value)
        guards.flush()
        mapped = left if is_cd else (left[1], left[0])
        return KernelResult(
            point=tuple(int(v) for v in left),
            mapped=tuple(int(v) for v in mapped),
        )
    except _FactorFoundError as error:
        return KernelResult(factor=error.divisor, exceptional=True)
    except _NonunitError as error:
        factor = int(error.divisor) if error.divisor < n else None
        return KernelResult(factor=factor, exceptional=True)
    except _ExceptionalError:
        return KernelResult(exceptional=True)
