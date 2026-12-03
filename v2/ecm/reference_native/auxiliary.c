#include "curve.h"

typedef struct {
    ref_residue x, y, z;
    bool infinity;
} auxiliary_point;

static int aux_divisor(ref_batch *batch, const ref_residue *value)
{
    ref_gcd(batch->factor, value, batch->n, &batch->mod);
    if (mpz_cmp_ui(batch->factor, 1) == 0) {
        return 0;
    }
    return mpz_cmp(batch->factor, batch->n) == 0 ? -1 : 1;
}

/* The batch-2 constructor walks an auxiliary short Weierstrass curve
 * in Jacobian coordinates. Tangent and chord denominators are checked
 * over the composite ring before using those formulas. */
static int auxiliary_double(auxiliary_point *point, ref_batch *batch)
{
    if (point->infinity) {
        return 0;
    }
    int divisor = aux_divisor(batch, &point->y);
    if (divisor) {
        point->infinity = divisor < 0;
        return divisor > 0;
    }

    /* Jacobian tangent at (X/Z^2,Y/Z^3) on a curve with a=0. */
    const ref_modulus *mod = &batch->mod;
    ref_residue xx, yy, yyyy, slope, intercept, twice;
    ref_square(&xx, &point->x, mod);
    ref_square(&yy, &point->y, mod);
    ref_square(&yyyy, &yy, mod);
    ref_mul(&intercept, &point->x, &yy, mod);
    ref_add(&intercept, &intercept, &intercept, mod);
    ref_add(&intercept, &intercept, &intercept, mod);
    ref_add(&slope, &xx, &xx, mod);
    ref_add(&slope, &slope, &xx, mod);

    ref_mul(&point->z, &point->z, &point->y, mod);
    ref_add(&point->z, &point->z, &point->z, mod);
    ref_add(&twice, &intercept, &intercept, mod);
    ref_square(&point->x, &slope, mod);
    ref_sub(&point->x, &point->x, &twice, mod);
    ref_sub(&intercept, &intercept, &point->x, mod);
    ref_mul(&point->y, &slope, &intercept, mod);
    ref_add(&yyyy, &yyyy, &yyyy, mod);
    ref_add(&yyyy, &yyyy, &yyyy, mod);
    ref_add(&yyyy, &yyyy, &yyyy, mod);
    ref_sub(&point->y, &point->y, &yyyy, mod);
    return 0;
}

static int auxiliary_add(auxiliary_point *point, const auxiliary_point *base,
                          ref_batch *batch)
{
    if (point->infinity) {
        *point = *base;
        return 0;
    }

    const ref_modulus *mod = &batch->mod;
    ref_residue zz, dx, dy;
    ref_square(&zz, &point->z, mod);
    ref_mul(&dx, &base->x, &zz, mod);
    ref_sub(&dx, &dx, &point->x, mod);
    ref_mul(&dy, &base->y, &point->z, mod);
    ref_mul(&dy, &dy, &zz, mod);
    ref_sub(&dy, &dy, &point->y, mod);

    int divisor = aux_divisor(batch, &dx);
    if (divisor > 0) {
        return 1;
    }
    if (divisor < 0) {
        /* Equal affine abscissae can mean equality on one factor and
         * opposite points on another. Check the ordinate before branching. */
        divisor = aux_divisor(batch, &dy);
        if (divisor < 0) {
            return auxiliary_double(point, batch);
        }
        point->infinity = divisor == 0;
        return divisor > 0;
    }

    ref_residue dx_squared, dx_cubed, scaled_x, difference;
    ref_square(&dx_squared, &dx, mod);
    ref_mul(&dx_cubed, &dx_squared, &dx, mod);
    ref_mul(&scaled_x, &point->x, &dx_squared, mod);
    ref_mul(&point->z, &point->z, &dx, mod);
    ref_square(&point->x, &dy, mod);
    ref_sub(&point->x, &point->x, &dx_cubed, mod);
    ref_add(&difference, &scaled_x, &scaled_x, mod);
    ref_sub(&point->x, &point->x, &difference, mod);
    ref_sub(&difference, &scaled_x, &point->x, mod);
    ref_mul(&difference, &dy, &difference, mod);
    ref_mul(&point->y, &point->y, &dx_cubed, mod);
    ref_sub(&point->y, &difference, &point->y, mod);
    return 0;
}

int ref_batch_2_coefficient(ref_batch *batch, uint64_t sigma, ref_residue *d)
{
    /* Batch parameter 2 uses [sigma](-3,3) on y^2=x^3+36. A unit Z is
     * maintained by the checked tangent and chord denominators. */
    const ref_modulus *mod = &batch->mod;
    ref_residue zero = {0}, three = {0};
    ref_add(&three, &mod->one, &mod->one, mod);
    ref_add(&three, &three, &mod->one, mod);
    int divisor = aux_divisor(batch, &three);
    if (divisor) {
        return divisor;
    }

    auxiliary_point base = {.y = three, .z = mod->one};
    ref_sub(&base.x, &zero, &three, mod);
    auxiliary_point point = base;
    uint64_t bit = UINT64_C(1) << (62u - (unsigned)__builtin_clzll(sigma));
    for (; bit; bit >>= 1) {
        if (auxiliary_double(&point, batch) ||
            ((sigma & bit) && auxiliary_add(&point, &base, batch))) {
            return 1;
        }
    }
    if (point.infinity) {
        return -1;
    }

    /* x3=(3*x+y+6)/(2*(y-3)) = u/v. Homogenize both sides with Z^3.
     * Substituting into (A+2)/4 factors the resulting numerator as
     * (v-u)^3*(v+3*u), so only 16*u^3*v must be inverted. */
    ref_residue u, v, z3, xz3, term, denominator, inverse;
    ref_square(&z3, &point.z, mod);
    ref_mul(&z3, &z3, &point.z, mod);
    ref_mul(&z3, &z3, &three, mod);
    ref_mul(&xz3, &point.x, &point.z, mod);
    ref_mul(&xz3, &xz3, &three, mod);
    ref_sub(&v, &point.y, &z3, mod);
    ref_add(&v, &v, &v, mod);
    ref_add(&u, &z3, &z3, mod);
    ref_add(&u, &u, &xz3, mod);
    ref_add(&u, &u, &point.y, mod);

    int u_divisor = aux_divisor(batch, &u);
    if (u_divisor > 0) {
        return 1;
    }
    int v_divisor = aux_divisor(batch, &v);
    if (v_divisor || u_divisor) {
        return v_divisor ? v_divisor : u_divisor;
    }

    ref_square(&denominator, &u, mod);
    ref_mul(&denominator, &denominator, &u, mod);
    ref_mul(&denominator, &denominator, &v, mod);
    for (unsigned i = 0; i < 4; ++i) {
        ref_add(&denominator, &denominator, &denominator, mod);
    }
    mpz_ptr decoded = batch->scratch[0];
    ref_decode(decoded, &denominator, mod);
    if (!mpz_invert(decoded, decoded, batch->n) ||
        !ref_encode(&inverse, decoded, mod)) {
        return -2;
    }

    ref_sub(&term, &v, &u, mod);
    ref_square(d, &term, mod);
    ref_mul(d, d, &term, mod);
    ref_mul(&term, &u, &three, mod);
    ref_add(&term, &term, &v, mod);
    ref_mul(d, d, &term, mod);
    ref_mul(d, d, &inverse, mod);
    return 0;
}
