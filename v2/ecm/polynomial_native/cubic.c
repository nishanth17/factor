/* Quadratic and Dickson cubic roots for Factor's polynomial continuation. The x-only
 * input lifts using a quadratic twist. Baby and giant roots then
 * share the same invertible affine x-coordinate map. */
#include "internal.h"
#include "../reference_native/prac_residue.h"

#include <stdbool.h>
#include <stdlib.h>

enum { CUBIC_LANES = 48, CUBIC_DEGREE = 3 };

typedef struct {
    ref_residue x, y;
    bool infinity;
} cubic_point;

typedef struct {
    ref_modulus mod;
    ref_residue alpha;
    cubic_point base;
    mpz_t scratch;
} cubic_curve;

typedef struct {
    cubic_point point[CUBIC_DEGREE + 1];
    uint32_t position;
    unsigned degree;
} cubic_progression;

#ifdef REF_ARM64_PRAC
static bool integrated_product(ref_residue *out, const ref_residue *a,
                               const ref_residue *b, const ref_modulus *mod)
{
    if (!mod->prac_headroom || !prac_mul_arm64(out, a, b, mod)) return false;
    /* The integrated product is below 2N. Affine zero tests and
     * ordinary add/subtract require canonical residues. */
    prac_canonical(out, mod);
    return true;
}
#endif

static inline void cubic_product(ref_residue *out, const ref_residue *a,
                                 const ref_residue *b, const ref_modulus *mod)
{
#ifdef REF_ARM64_PRAC
    if (integrated_product(out, a, b, mod)) return;
#endif
    ref_mul(out, a, b, mod);
}

static inline void cubic_square(ref_residue *out, const ref_residue *value,
                                const ref_modulus *mod)
{
#ifdef REF_ARM64_PRAC
    if (integrated_product(out, value, value, mod)) return;
#endif
    ref_square(out, value, mod);
}

static bool zero(const ref_residue *value, const cubic_curve *curve)
{
    return mpn_zero_p(value->limb, curve->mod.size);
}

static int saturated(polynomial_context *c, unsigned event, uint64_t position)
{
    c->event = event;
    c->event_a = position;
    return c->terminal = c->error = POLYNOMIAL_SATURATED;
}

static int invert_integer(polynomial_context *c, mpz_ptr out, mpz_srcptr den,
                          mpz_ptr scratch)
{
    mpz_gcd(scratch, den, c->n);
    c->counts[C_GCD]++;
    if (mpz_cmp_ui(scratch, 1) == 0) {
        return mpz_invert(out, den, c->n) ? POLYNOMIAL_OK : (c->error = POLYNOMIAL_INVALID);
    }
    if (mpz_cmp(scratch, c->n) == 0) return saturated(c, 32, 0);
    return polynomial_found(c, scratch, 30, 0, 0);
}

static int initialize(polynomial_context *c, cubic_curve *curve)
{
    mpz_t a, b, x, third, value;
    mpz_inits(a, b, x, third, value, NULL);
    int status = POLYNOMIAL_INVALID;
    if (!ref_point_modulus_init(&curve->mod, c->n)) goto done;

    bool beta_saturated = false;
    if (c->curve_coefficients.length == 2) {
        mpz_set(a, c->curve_coefficients.v[0]);
        mpz_gcd(curve->scratch, c->curve_coefficients.v[1], c->n);
        c->counts[C_GCD]++;
        beta_saturated = mpz_cmp(curve->scratch, c->n) == 0;
        if (!beta_saturated && mpz_cmp_ui(curve->scratch, 1) != 0) {
            status = polynomial_found(c, curve->scratch, 1, 0, 0);
            goto done;
        }
        mpz_mul_ui(b, c->curve_coefficients.v[1], 4);
        mpz_mul(value, a, a);
        mpz_sub(value, value, b);
    } else {
        mpz_mul_ui(a, c->curve_coefficients.v[0], 4);
        mpz_sub_ui(a, a, 2);
        mpz_mod(a, a, c->n);
        mpz_mul(value, a, a);
        mpz_sub_ui(value, value, 4);
    }
    mpz_gcd(curve->scratch, value, c->n);
    c->counts[C_GCD]++;
    if (mpz_cmp_ui(curve->scratch, 1) != 0) {
        status = mpz_cmp(curve->scratch, c->n) == 0 ?
            saturated(c, 2, 0) : polynomial_found(c, curve->scratch, 1, 0, 0);
        goto done;
    }
    if (beta_saturated) {
        status = saturated(c, 2, 0);
        goto done;
    }
    if ((status = invert_integer(c, x, c->point.v[1], curve->scratch))) goto done;
    mpz_mul(x, x, c->point.v[0]);
    mpz_mod(x, x, c->n);

    /* B=x(x²+A*x+beta). With short coordinates X=B(x+A/3) and
     * Y=B², the short coefficient is B²(beta-A²/3). The implicit
     * Montgomery beta is one. The twist B must be a unit. */
    mpz_add(b, x, a);
    mpz_mul(b, b, x);
    if (c->curve_coefficients.length == 2) mpz_add(b, b, c->curve_coefficients.v[1]);
    else mpz_add_ui(b, b, 1);
    mpz_mul(b, b, x);
    mpz_mod(b, b, c->n);
    mpz_gcd(curve->scratch, b, c->n);
    c->counts[C_GCD]++;
    if (mpz_cmp_ui(curve->scratch, 1) != 0) {
        status = mpz_cmp(curve->scratch, c->n) == 0 ?
            saturated(c, 32, 0) : polynomial_found(c, curve->scratch, 30, 0, 0);
        goto done;
    }
    mpz_set_ui(third, 3);
    if ((status = invert_integer(c, third, third, curve->scratch))) goto done;
    mpz_mul(value, a, third);
    mpz_add(value, value, x);
    mpz_mul(value, value, b);
    mpz_mod(value, value, c->n);
    status = POLYNOMIAL_INVALID;
    if (!ref_encode(&curve->base.x, value, &curve->mod)) goto done;

    mpz_mul(value, b, b);
    mpz_mod(value, value, c->n);
    if (!ref_encode(&curve->base.y, value, &curve->mod)) goto done;
    mpz_mul(x, a, a);
    mpz_mul(x, x, third);
    if (c->curve_coefficients.length == 2) mpz_sub(x, c->curve_coefficients.v[1], x);
    else mpz_ui_sub(x, 1, x);
    mpz_mul(value, value, x);
    mpz_mod(value, value, c->n);
    if (!ref_encode(&curve->alpha, value, &curve->mod)) goto done;
    curve->base.infinity = false;
    status = POLYNOMIAL_OK;
done:
    mpz_clears(a, b, x, third, value, NULL);
    return c->error = status;
}

static int invert(polynomial_context *c, cubic_curve *curve, ref_residue *out,
                   const ref_residue *products, const ref_residue *denominators,
                   const uint32_t *labels, unsigned count)
{
    ref_decode(curve->scratch, products, &curve->mod);
    if (mpz_invert(curve->scratch, curve->scratch, c->n)) {
        return ref_encode(out, curve->scratch, &curve->mod) ?
            POLYNOMIAL_OK : (c->error = POLYNOMIAL_INVALID);
    }

    /* The product is a nonunit. Its Montgomery factor preserves gcd.
     * A fully saturated product can still contain a proper factor. */
    ref_gcd(curve->scratch, products, c->n, &curve->mod);
    c->counts[C_GCD]++;
    if (mpz_cmp(curve->scratch, c->n) < 0) {
        return polynomial_found(c, curve->scratch, 30, count == 1 ? labels[0] : 0, 0);
    }
    for (unsigned i = 0; i < count; ++i) {
        if (polynomial_check(c)) return c->error;
        c->counts[C_RECOVERY]++;
        c->counts[C_WORK]++;
        ref_gcd(curve->scratch, &denominators[i], c->n, &curve->mod);
        c->counts[C_GCD]++;
        if (mpz_cmp_ui(curve->scratch, 1) > 0 && mpz_cmp(curve->scratch, c->n) < 0) {
            return polynomial_found(c, curve->scratch, 31, labels[i], 0);
        }
    }
    return saturated(c, 32, 0);
}

static void from_slope(cubic_point *out, const cubic_point *left,
                       const cubic_point *right, const ref_residue *slope,
                       const cubic_curve *curve)
{
    ref_residue x, y;
    cubic_square(&x, slope, &curve->mod);
    ref_sub(&x, &x, &left->x, &curve->mod);
    ref_sub(&x, &x, &right->x, &curve->mod);
    ref_sub(&y, &left->x, &x, &curve->mod);
    cubic_product(&y, &y, slope, &curve->mod);
    ref_sub(&y, &y, &left->y, &curve->mod);
    *out = (cubic_point){x, y, false};
}

static int add(polynomial_context *c, cubic_curve *curve, cubic_point *out,
                const cubic_point *left, const cubic_point *right,
                uint32_t label)
{
    c->counts[C_POINT]++;
    c->counts[C_WORK] += 12;
    if (left->infinity || right->infinity) {
        *out = left->infinity ? *right : *left;
        return POLYNOMIAL_OK;
    }

    ref_residue denominator, numerator, slope;
    ref_sub(&denominator, &right->x, &left->x, &curve->mod);
    ref_sub(&numerator, &right->y, &left->y, &curve->mod);
    if (zero(&denominator, curve)) {
        ref_add(&denominator, &right->y, &left->y, &curve->mod);
        if (zero(&denominator, curve)) {
            *out = (cubic_point){.infinity = true};
            return POLYNOMIAL_OK;
        }
        if (!zero(&numerator, curve)) {
            /* Equal X can pair opposite signs modulo only some primes. */
            ref_gcd(curve->scratch, &numerator, c->n, &curve->mod);
            c->counts[C_GCD]++;
            if (mpz_cmp_ui(curve->scratch, 1) > 0 && mpz_cmp(curve->scratch, c->n) < 0) {
                return polynomial_found(c, curve->scratch, 31, label, 0);
            }
            return c->error = POLYNOMIAL_INVALID;
        }
        ref_residue square;
        cubic_square(&square, &left->x, &curve->mod);
        ref_add(&numerator, &square, &square, &curve->mod);
        ref_add(&numerator, &numerator, &square, &curve->mod);
        ref_add(&numerator, &numerator, &curve->alpha, &curve->mod);
    }

    if (invert(c, curve, &slope, &denominator, &denominator, &label, 1)) {
        return c->error;
    }
    cubic_product(&slope, &slope, &numerator, &curve->mod);
    from_slope(out, left, right, &slope, curve);
    return POLYNOMIAL_OK;
}

typedef struct {
    /* The seed scalars are the absolute values of signed 128-bit integers. */
    cubic_point points[128];
    unsigned known;
} cubic_powers;

static int multiply(polynomial_context *c, cubic_curve *curve, cubic_powers *powers,
                     cubic_point *out, __int128 scalar, uint32_t label)
{
    *out = (cubic_point){.infinity = true};
    bool negative = scalar < 0;
    unsigned __int128 bits = negative ? -(unsigned __int128)scalar : (unsigned __int128)scalar;
    for (unsigned bit = 0; bits; ++bit) {
        const cubic_point *point = &powers->points[bit];
        if (bits & 1) {
            if (negative && !point->infinity) {
                const ref_residue origin = {{0}};
                cubic_point reverse = *point;
                ref_sub(&reverse.y, &origin, &reverse.y, &curve->mod);
                if (add(c, curve, out, out, &reverse, label)) return c->error;
            } else if (add(c, curve, out, out, point, label)) {
                return c->error;
            }
        }
        bits >>= 1;
        if (bits && bit + 1 == powers->known) {
            /* Only extend after the current addition. A new double can
             * expose a nonunit at the same position as the old ladder. */
            if (add(c, curve, &powers->points[bit + 1], point, point, label)) return c->error;
            ++powers->known;
        }
    }
    return POLYNOMIAL_OK;
}

static int advance(polynomial_context *c, cubic_curve *curve, cubic_progression *work,
                    unsigned lanes, uint32_t stop, uint32_t stride)
{
    ref_residue prefixes[CUBIC_LANES * CUBIC_DEGREE + 1];
    ref_residue denominators[CUBIC_LANES * CUBIC_DEGREE];
    uint32_t labels[CUBIC_LANES * CUBIC_DEGREE];
    unsigned expected[CUBIC_LANES * CUBIC_DEGREE];
    cubic_point next[CUBIC_LANES * CUBIC_DEGREE];
    unsigned count = 0;
    prefixes[0] = curve->mod.one;
    for (unsigned i = 0; i < lanes; ++i) {
        if (work[i].position + stride >= stop) continue;
        for (unsigned j = 0; j < work[i].degree; ++j) {
            unsigned index = i * CUBIC_DEGREE + j;
            const cubic_point *left = &work[i].point[j], *right = left + 1;
            if (!left->infinity && !right->infinity) {
                ref_sub(&denominators[count], &right->x, &left->x, &curve->mod);
                if (!zero(&denominators[count], curve)) {
                    expected[count] = index;
                    labels[count] = work[i].position + stride;
                    cubic_product(&prefixes[count + 1], &prefixes[count],
                                  &denominators[count], &curve->mod);
                    ++count;
                    continue;
                }
            }
            if (add(c, curve, &next[index], left, right, work[i].position + stride)) {
                return c->error;
            }
        }
    }

    c->counts[C_POINT] += count;
    c->counts[C_WORK] += 15 * count;
    ref_residue reciprocal;
    if (count && invert(c, curve, &reciprocal, &prefixes[count],
                       denominators, labels, count)) return c->error;
    while (count) {
        --count;
        unsigned index = expected[count];
        const cubic_point *left = &work[index / CUBIC_DEGREE].point[index % CUBIC_DEGREE];
        const cubic_point *right = left + 1;
        ref_residue slope, numerator;
        ref_sub(&numerator, &right->y, &left->y, &curve->mod);
        cubic_product(&slope, &reciprocal, &prefixes[count], &curve->mod);
        cubic_product(&reciprocal, &reciprocal, &denominators[count], &curve->mod);
        cubic_product(&slope, &slope, &numerator, &curve->mod);
        from_slope(&next[index], left, right, &slope, curve);
    }
    for (unsigned i = 0; i < lanes; ++i) {
        work[i].position += stride;
        if (work[i].position >= stop) continue;
        for (unsigned j = 0; j < work[i].degree; ++j) {
            work[i].point[j] = next[i * CUBIC_DEGREE + j];
        }
    }
    return POLYNOMIAL_OK;
}

static unsigned gcd_word(unsigned a, unsigned b)
{
    while (b) {
        unsigned temporary = a % b;
        a = b;
        b = temporary;
    }
    return a;
}

/* Dickson D3(x, 1) is x^3 - 3*x. Its third finite difference is constant
 * at a fixed stride. Group additions can advance the resulting points
 * after seeding each difference with a scalar multiplication. */
static void differences(__int128 values[CUBIC_DEGREE + 1], unsigned degree)
{
    for (unsigned i = 0; i < degree; ++i) {
        values[i] = values[i + 1] - values[i];
    }
}

static int seed(polynomial_context *c, cubic_curve *curve, cubic_progression *out,
                unsigned *lanes, uint32_t first, uint32_t step,
                uint32_t stop, uint32_t stride, bool coprime)
{
    /* For a cubic F, the d-th stride difference G_d is a polynomial
     * of degree 3-d in its starting argument. Seed four progressions in
     * the earlier direction, then read G_d at every lane's start. This
     * needs ten scalar products instead of four per lane. */
    cubic_progression polynomials[CUBIC_DEGREE + 1];
    cubic_powers powers;
    powers.points[0] = curve->base;
    powers.known = 1;
    unsigned degree = c->extension;
    for (unsigned d = 0; d <= degree; ++d) {
        cubic_progression *work = &polynomials[d];
        work->position = first;
        work->degree = degree - d;
        /* Bounds keep every argument near 10^9. Cubic differences fit
         * signed 128 bits even at the largest admitted wheel. */
        __int128 net[CUBIC_DEGREE + 1];
        for (unsigned e = 0; e <= work->degree; ++e) {
            __int128 values[CUBIC_DEGREE + 1];
            for (unsigned j = 0; j <= d; ++j) {
                __int128 x = first + (__int128)e * step + (__int128)j * stride;
                if (degree == POLYNOMIAL_SQUARE_13) {
                    if (coprime) {
                        /* The seeds stay in a single residue class mod 6.
                         * Reflect that whole progression, including its
                         * extrapolated positions past the wheel. */
                        if (x % 6 != 1) x = c->wheel - x;
                        x *= POLYNOMIAL_SQUARE_STRIDE;
                    }
                    values[j] = x * x;
                } else {
                    values[j] = x * (x * x - 3);
                }
            }
            for (unsigned j = 0; j < d; ++j) differences(values, d - j);
            net[e] = values[0];
        }
        for (unsigned e = 0; e <= work->degree; ++e) {
            if (polynomial_check(c) || multiply(c, curve, &powers, &work->point[e], net[0], first)) {
                return c->error;
            }
            differences(net, work->degree - e);
        }
    }

    for (uint32_t position = first; position < stop; position += step) {
        if (polynomial_check(c)) return c->error;
        bool selected = coprime ? gcd_word(position, stride) == 1 :
            degree != POLYNOMIAL_SQUARE_13 || (position / c->wheel) % POLYNOMIAL_SQUARE_STRIDE != 0;
        if (selected) {
            if (*lanes == CUBIC_LANES) return c->error = POLYNOMIAL_INVALID;
            cubic_progression *work = &out[(*lanes)++];
            work->position = position;
            work->degree = degree;
            for (unsigned d = 0; d <= degree; ++d) {
                work->point[d] = polynomials[d].point[0];
            }
        }
        if (advance(c, curve, polynomials, degree + 1, stop, step)) {
            return c->error;
        }
    }
    return POLYNOMIAL_OK;
}

static int by_position(const void *left, const void *right)
{
    uint32_t a = ((const cubic_progression *)left)->position;
    uint32_t b = ((const cubic_progression *)right)->position;
    return (a > b) - (a < b);
}

int polynomial_cubic_roots(polynomial_context *c, polynomial_poly *out, uint32_t first_giant,
                    uint32_t stop_giant)
{
    /* Publish in the same order as the evaluator and saturation replay. */
    bool babies = first_giant == 0;
    bool square = c->extension == POLYNOMIAL_SQUARE_13;
    unsigned phase = c->observed ? polynomial_trace_enter(c, P_POINTS) : 0;
    /* A quadratic giant lane advances by a multiple of 13 rows, keeping
     * included and omitted residues in separate lanes. */
    unsigned lane_span = square ?
        CUBIC_LANES / POLYNOMIAL_SQUARE_STRIDE * POLYNOMIAL_SQUARE_STRIDE : CUBIC_LANES;
    uint32_t stride = babies ? 210 : lane_span * c->wheel;
    uint32_t stop = babies ? c->wheel / 2 : stop_giant * c->wheel;
    size_t expected = babies ? c->degree : stop_giant - first_giant;
    if (square && !babies) {
        expected -= (stop_giant - 1) / POLYNOMIAL_SQUARE_STRIDE -
                    (first_giant - 1) / POLYNOMIAL_SQUARE_STRIDE;
        if (!expected) {
            int status = polynomial_resize(c, out, 0);
            polynomial_trace_leave(c, phase);
            return status;
        }
    }
    cubic_progression work[CUBIC_LANES];
    unsigned lanes = 0, written = 0;
    cubic_curve curve;
    mpz_init(curve.scratch);
    if (initialize(c, &curve) || polynomial_resize(c, out, expected)) goto done;
    if (babies) {
        if (square) {
            /* The 5 mod 6 offsets are reflected within their own lanes.
             * Restore wheel order for tree construction and replay. */
            if (seed(c, &curve, work, &lanes, 1, 6, stride, stride, true) ||
                seed(c, &curve, work, &lanes, 5, 6, stride, stride, true)) goto done;
            qsort(work, lanes, sizeof(*work), by_position);
        } else if (seed(c, &curve, work, &lanes, 1, 2, stride, stride, true)) {
            goto done;
        }
    } else {
        uint32_t start = first_giant * c->wheel;
        uint32_t lane_stop = start + stride;
        if (lane_stop > stop) lane_stop = stop;
        if (seed(c, &curve, work, &lanes, start, c->wheel, lane_stop, stride, false)) goto done;
    }

    while (written < expected) {
        if (polynomial_check(c)) goto done;
        bool remaining = false;
        for (unsigned i = 0; i < lanes; ++i) {
            uint32_t position = work[i].position;
            if (position >= stop) continue;
            remaining = true;
            if (babies && (written == expected || c->babies[written] != position)) continue;
            if (work[i].point[0].infinity) {
                saturated(c, 32, position);
                goto done;
            }
            ref_decode(out->v[written++], &work[i].point[0].x, &curve.mod);
            c->counts[C_NORMALIZE]++;
            c->counts[C_WORK]++;
        }
        if (!remaining) {
            c->error = POLYNOMIAL_INVALID;
            goto done;
        }
        if (written < expected && advance(c, &curve, work, lanes, stop, stride)) goto done;
    }
done:
    mpz_clear(curve.scratch);
    polynomial_trace_leave(c, phase);
    return c->error;
}
