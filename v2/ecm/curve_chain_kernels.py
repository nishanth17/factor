"""Exact full-point chains with model-specific arithmetic and guards."""

from . import curve_exact_chains as chains
from . import curve_jkl as models
from .curve_families import _NonunitError
from .curve_optimized_kernels import (
    Guards,
    KernelResult,
    _ExceptionalError,
    _FactorFoundError,
)
from .curve_optimized_setup import inverse, invert_batch


def multiply(
    point,
    chain,
    a,
    d,
    n,
    budget,
    *,
    model="edwards",
    pooled=True,
    fast=True,
    affine_base=False,
    backend="python-int",
    cached_addends=True,
    normalized_table=False,
    coefficient_free=False,
    inverse_d=None,
    coordinate_scheduling=True,
    final=False,
):
    """Return a checked point or a factor/exception requiring exact replay."""
    if model not in ("edwards", "hessian") or backend not in (
        "python-int",
        "gmpy2",
    ):
        raise ValueError("unsupported arithmetic model/backend")
    budget.consume(64)
    models.verify(point, a, d, n, model)
    # Preserve genuinely small signed parameters instead of multiplying by
    # N-1 for the a=-1 specialization. All formula exits remain canonical.
    a, d = (a if a <= n // 2 else a - n), (d if d <= n // 2 else d - n)
    if backend == "gmpy2":
        import gmpy2

        point = tuple(map(gmpy2.mpz, point))
        a, d, n = map(gmpy2.mpz, (a, d, n))
    guards = Guards(n, budget)
    try:
        # Full-point laws do not share Montgomery's X/Z frontier proof.
        # Preserve all component factors before any coordinate is discarded.
        for value in point:
            guards.add(value)
        if affine_base:
            iz = invert_batch((point[2],), n, budget, first=True)[0]
            point = tuple(value * iz % n for value in point)
        if model == "hessian" and inverse_d is None:
            inverse_d = inverse(d, n, budget)
        cached = {}
        extended = True
        direct_output = False
        needs_extended = {chain.output}
        for op, left, right in chain.actions:
            if op in (4, 5):
                needs_extended.update((left, right))
            elif op == 3 and not fast:
                needs_extended.add(left)

        def select_output(index):
            nonlocal extended, direct_output
            extended = not coordinate_scheduling or index in needs_extended
            direct_output = (
                final
                and model == "edwards"
                and index == chain.output == len(chain.actions)
            )

        def finish_edwards(e, f, g, h):
            if direct_output:
                # Y/Z = (g*h)/(f*g). Preserve the cancelled g and every
                # omitted-coordinate factor before returning the x-only map.
                for value in (e, f, g, h):
                    guards.add(value)
                return (f + h) % n, (f - h) % n
            return accept(
                (
                    e * f % n,
                    g * h % n,
                    f * g % n,
                    e * h % n if extended else None,
                )
            )

        def normalize(values):
            guards.flush()
            if not values:
                return []
            inverses = invert_batch(
                tuple(value[2] for value in values), n, budget
            )
            budget.consume(4 * len(values))
            return [
                tuple(c * iz % n if c is not None else None for c in value)
                for value, iz in zip(values, inverses)
            ]

        def terms(value):
            if cached_addends and value in cached:
                return cached[value]
            budget.consume(4)
            x, y, z = value[:3]
            result = (
                (x + y, None if coefficient_free else d * value[3] % n)
                if model == "edwards"
                else (a * x % n,)
            )
            if cached_addends and len(cached) < 128:
                cached[value] = result
            return result

        def accept(result):
            if pooled:
                for value in result:
                    if value is not None:
                        guards.add(value)
            else:
                models.checked(result, a, d, n, budget, model)
            return result

        def add(left, right):
            if model == "hessian":
                x, y, z = left
                u, v, w = right
                if x == 0 and (y + z) % n == 0:
                    return right
                if u == 0 and (v + w) % n == 0:
                    return left
                # Fixed-addend a*X2 is cached; Z2=1 saves two products.
                aa, bb = (x, z) if w == 1 else (x * w % n, z * w % n)
                cc, dd, ee, ff = (
                    y * u % n,
                    y * v % n,
                    z * v % n,
                    x * terms(right)[0] % n,
                )
                if fast:
                    g, h = (dd + bb) * (aa - cc), (dd - bb) * (aa + cc)
                    j, k = (dd + ff) * (aa - ee), (dd - ff) * (aa + ee)
                    result = (
                        (g - h) % n,
                        (k - j) % n,
                        (j + k - g - h - 2 * (bb - ff) * (cc + ee)) % n,
                    )
                else:
                    result = (
                        (aa * bb - cc * dd) % n,
                        (dd * ee - ff * aa) % n,
                        (ff * cc - bb * ee) % n,
                    )
            else:
                x, y, z, t = left
                u, v, w, s = right
                uv, ds = terms(right)
                xx, yy = x * u % n, y * v % n
                if coefficient_free:
                    # EFD add-2008-hwcd-2; exceptional sums replay exactly.
                    c, dd = z * s % n, t if w == 1 else t * w % n
                    e, f = (dd + c) % n, ((x - y) * uv + yy - xx) % n
                    g, h = (yy + a * xx) % n, (dd - c) % n
                    return finish_edwards(e, f, g, h)
                else:
                    tt, zz = t * ds % n, z if w == 1 else z * w % n
                    e = ((x + y) * uv - xx - yy) % n
                    f, g, h = (zz - tt) % n, (zz + tt) % n, (yy - a * xx) % n
                    return finish_edwards(e, f, g, h)
            return accept(result)

        def double(value):
            if direct_output:
                x, y, z, _ = value
                xx, yy, zz = x * x % n, y * y % n, 2 * z * z % n
                aa = a * xx % n
                e, g = ((x + y) ** 2 - xx - yy) % n, (aa + yy) % n
                return finish_edwards(e, (g - zz) % n, g, (aa - yy) % n)
            return accept(
                models.hessian_double(value, a, d, n, fast=fast)
                if model == "hessian"
                else models.edwards_double(value, a, n, extended=extended)
            )

        def triple(value):
            if direct_output and fast:
                x, y, z, _ = value
                yy, axx = y * y % n, a * x * x % n
                ap = (yy + axx) % n
                b = 2 * (2 * z * z - ap) % n
                xb, yb, aa = axx * b % n, yy * b % n, ap * (yy - axx) % n
                xe, yh = x * (yb + aa) % n, y * (xb - aa) % n
                zf, zg = z * (aa - yb) % n, z * (aa + xb) % n
                for component in (xe, yh, zf, zg):
                    guards.add(component)
                return (zf + yh) % n, (zf - yh) % n
            if model == "hessian" and fast:
                return accept(models.hessian_triple(value, a, inverse_d, n))
            if model == "edwards" and fast:
                return accept(
                    models.edwards_triple(value, a, n, extended=extended)
                )
            if model == "edwards":
                doubled = accept(models.edwards_double(value, a, n))
                return add(doubled, value)
            return add(double(value), value)

        def negate(value):
            x, y, z = value[:3]
            return (
                (x, z, y)
                if model == "hessian"
                else (-x % n, y, z, -value[3] % n)
            )

        result = chains.execute(
            chain,
            point,
            add,
            double,
            triple,
            negate,
            budget,
            normalize=normalize if normalized_table else None,
            action_hook=select_output,
        )
        guards.flush()
        result = tuple(map(int, result))
        if final and model == "edwards":
            from .curve_optimized_kernels import check_chart

            mapped = (
                result
                if len(result) == 2
                else ((result[2] + result[1]) % n, (result[2] - result[1]) % n)
            )
            mapped, factor = check_chart(mapped, n, budget)
            return KernelResult(
                mapped=mapped,
                factor=factor,
                exceptional=mapped is None and factor is None,
            )
        models.checked(result, a, d, n, budget, model)
        return KernelResult(point=result)
    except _FactorFoundError as error:
        return KernelResult(factor=error.divisor)
    except _NonunitError as error:
        return KernelResult(
            factor=int(error.divisor) if error.divisor < n else None,
            exceptional=error.divisor == n,
        )
    except _ExceptionalError:
        return KernelResult(exceptional=True)
