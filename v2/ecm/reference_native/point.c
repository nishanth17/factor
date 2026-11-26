#include "point.h"

#include <string.h>

static void point_copy(ref_point *out, const ref_point *p, const ref_modulus *mod)
{
    size_t bytes = (size_t)mod->size * sizeof(mp_limb_t);
    memcpy(out->x.limb, p->x.limb, bytes);
    memcpy(out->z.limb, p->z.limb, bytes);
}

static void double_components(ref_point *out, ref_residue *sum,
                              ref_residue *difference, const ref_a24 *a24,
                              const ref_modulus *mod)
{
    ref_residue delta, mixed;
    ref_square(sum, sum, mod);
    ref_square(difference, difference, mod);
    ref_sub(&delta, sum, difference, mod);
    if (a24->dyadic_numerator) {
        ref_mul_dyadic(&mixed, &delta, a24->dyadic_numerator, mod);
    } else {
        ref_mul(&mixed, &a24->encoded, &delta, mod);
    }
    ref_add(&mixed, &mixed, difference, mod);

    ref_mul(&out->x, sum, difference, mod);
    ref_mul(&out->z, &delta, &mixed, mod);
}

void ref_double(ref_point *out, const ref_point *p, const ref_a24 *a24,
                const ref_modulus *mod)
{
    ref_residue sum, difference;
    ref_add(&sum, &p->x, &p->z, mod);
    ref_sub(&difference, &p->x, &p->z, mod);
    double_components(out, &sum, &difference, a24, mod);
}

static inline void add_components(ref_point *out, const ref_residue *a,
                                  const ref_residue *b, ref_residue *sum,
                                  ref_residue *delta, const ref_point *difference,
                                  const ref_modulus *mod)
{
    ref_add(sum, a, b, mod);
    ref_sub(delta, a, b, mod);
    ref_square(sum, sum, mod);
    ref_square(delta, delta, mod);

    /* Read both coordinates before publishing, including out == difference. */
    ref_mul(sum, sum, &difference->z, mod);
    ref_mul(&out->z, delta, &difference->x, mod);
    memcpy(out->x.limb, sum->limb, (size_t)mod->size * sizeof(mp_limb_t));
}

void ref_difference_add(ref_point *out, const ref_point *p, const ref_point *q,
                        const ref_point *difference, const ref_modulus *mod)
{
    ref_residue a, b, c, d;
    ref_add(&a, &p->x, &p->z, mod);
    ref_sub(&b, &p->x, &p->z, mod);
    ref_add(&c, &q->x, &q->z, mod);
    ref_sub(&d, &q->x, &q->z, mod);
    ref_mul(&a, &a, &d, mod);
    ref_mul(&b, &b, &c, mod);
    add_components(out, &a, &b, &c, &d, difference, mod);
}

static inline void ladder_products(const ref_point *twice, const ref_point *total,
                                   ref_residue *sum, ref_residue *delta,
                                   ref_residue *other_sum, ref_residue *other_delta,
                                   const ref_modulus *mod)
{
    ref_add(sum, &twice->x, &twice->z, mod);
    ref_sub(delta, &twice->x, &twice->z, mod);
    ref_add(other_sum, &total->x, &total->z, mod);
    ref_sub(other_delta, &total->x, &total->z, mod);
    ref_mul(other_delta, sum, other_delta, mod);
    ref_mul(other_sum, delta, other_sum, mod);
}

static void ladder_step(ref_point *twice, ref_point *total,
                        const ref_point *difference, const ref_a24 *a24,
                        const ref_modulus *mod)
{
    ref_residue sum, delta, other_sum, other_delta;
    ladder_products(twice, total, &sum, &delta, &other_sum, &other_delta, mod);

    /* The two formulas share the doubled point's sum and difference.
     * The differential formula squares the difference of its products,
     * so swapping its input points only negates a value before squaring. */
    double_components(twice, &sum, &delta, a24, mod);
    add_components(total, &other_delta, &other_sum, &sum, &delta,
                   difference, mod);
}

void ref_batch_ladder_bit(ref_point *lower, ref_point *upper, bool set, bool last,
                          const ref_a24 *a24, const ref_modulus *mod)
{
    if (last && !set) {
        ref_double(lower, lower, a24, mod);
        return;
    }

    ref_point *twice = set ? upper : lower;
    ref_point *total = set ? lower : upper;
    ref_residue sum, delta, other_sum, other_delta;
    ladder_products(twice, total, &sum, &delta, &other_sum, &other_delta, mod);
    if (!last) {
        double_components(twice, &sum, &delta, a24, mod);
    }

    /* The fixed difference (2:1) needs no modular product with Z and
     * only an addition to multiply by X. */
    ref_add(&sum, &other_delta, &other_sum, mod);
    ref_sub(&delta, &other_delta, &other_sum, mod);
    ref_square(&total->x, &sum, mod);
    ref_square(&delta, &delta, mod);
    ref_add(&total->z, &delta, &delta, mod);
}

void ref_multiply(ref_point *out, const ref_point *p, uint32_t scalar,
                  const ref_a24 *a24, const ref_modulus *mod)
{
    if (scalar < 2) {
        if (!scalar) {
            size_t bytes = (size_t)mod->size * sizeof(mp_limb_t);
            memcpy(out->x.limb, mod->one.limb, bytes);
            memset(out->z.limb, 0, bytes);
        } else if (out != p) {
            point_copy(out, p, mod);
        }
        return;
    }
    if (scalar == 2) {
        ref_double(out, p, a24, mod);
        return;
    }

    /* Adjacent multiples always have the original point as their difference.
     * Keep that point live if the caller reuses its slot for the result. */
    ref_point lower, upper;
    point_copy(&lower, p, mod);
    ref_double(&upper, p, a24, mod);

    uint32_t mask = 1u << (30u - (unsigned)__builtin_clz(scalar));
    for (; mask > 1; mask >>= 1) {
        if (scalar & mask) {
            ladder_step(&upper, &lower, p, a24, mod);
        } else {
            ladder_step(&lower, &upper, p, a24, mod);
        }
    }

    /* Only the lower multiple survives the final bit. Both point formulas
     * consume their inputs before overwriting an aliased output. */
    if (scalar & 1u) {
        ref_difference_add(out, &lower, &upper, p, mod);
    } else {
        ref_double(out, &lower, a24, mod);
    }
}
