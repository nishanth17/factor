#include "chain.h"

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

static bool usable_difference(const ref_point *point, const ref_modulus *mod)
{
    return !mpn_zero_p(point->x.limb, mod->size) &&
           !mpn_zero_p(point->z.limb, mod->size);
}

static void swap_slots(ref_point **first, ref_point **second)
{
    ref_point *temporary = *first;
    *first = *second;
    *second = temporary;
}

bool ref_prac_multiply(ref_point *out, const ref_point *point,
                       const unsigned char *codes, size_t count,
                       const ref_a24 *a24, const ref_modulus *mod)
{
    ref_point slots[5];
    ref_point *a = &slots[0], *b = &slots[1], *difference = &slots[2];
    ref_point *temporary = &slots[3], *other = &slots[4];
    ref_double(a, point, a24, mod);
    point_copy(b, point, mod);
    point_copy(difference, point, mod);

    /* The target scalar is d*A+e*B. The other live register is A-B up
     * to sign, which suffices for the Montgomery x-only formula. */
    for (size_t i = 0; i < count; ++i) {
        unsigned code = codes[i];
        if (code & REF_PRAC_REVERSE) {
            swap_slots(&a, &b);
        }
        switch (code & ~REF_PRAC_REVERSE) {
        case REF_PRAC_ADD:
            if (!usable_difference(difference, mod)) return false;
            ref_difference_add(temporary, b, a, difference, mod);
            swap_slots(&b, &difference);
            swap_slots(&b, &temporary);
            break;
        case REF_PRAC_THIRDS:
            if (!usable_difference(difference, mod) ||
                !usable_difference(a, mod) || !usable_difference(b, mod)) {
                return false;
            }
            ref_difference_add(temporary, a, b, difference, mod);
            ref_difference_add(other, temporary, a, b, mod);
            ref_difference_add(b, b, temporary, a, mod);
            swap_slots(&a, &other);
            break;
        case REF_PRAC_ADD_DOUBLE_A:
            if (!usable_difference(difference, mod)) return false;
            ladder_step(a, b, difference, a24, mod);
            break;
        case REF_PRAC_DIFF_DOUBLE_A:
            if (!usable_difference(b, mod)) return false;
            ladder_step(a, difference, b, a24, mod);
            break;
        case REF_PRAC_TRIPLE_A_DIFF:
            if (!usable_difference(a, mod) ||
                !usable_difference(difference, mod)) {
                return false;
            }
            ref_double(temporary, a, a24, mod);
            ref_difference_add(other, a, b, difference, mod);
            ref_difference_add(a, temporary, a, a, mod);
            ref_difference_add(difference, temporary, other, difference, mod);
            swap_slots(&b, &difference);
            break;
        case REF_PRAC_TRIPLE_A_SUM:
            if (!usable_difference(difference, mod) ||
                !usable_difference(a, mod) || !usable_difference(b, mod)) {
                return false;
            }
            ref_difference_add(temporary, a, b, difference, mod);
            ref_difference_add(b, temporary, a, b, mod);
            ref_double(temporary, a, a24, mod);
            ref_difference_add(a, temporary, a, a, mod);
            break;
        case REF_PRAC_TRIPLE_A_SWAP:
            if (!usable_difference(difference, mod) ||
                !usable_difference(a, mod) || !usable_difference(b, mod)) {
                return false;
            }
            ref_difference_add(temporary, a, b, difference, mod);
            ref_difference_add(difference, difference, a, b, mod);
            swap_slots(&b, &temporary);
            ref_double(temporary, a, a24, mod);
            ref_difference_add(a, temporary, a, a, mod);
            break;
        case REF_PRAC_DIFF_DOUBLE_B:
            if (!usable_difference(a, mod)) return false;
            ladder_step(b, difference, a, a24, mod);
            break;
        default:
            return false;
        }
    }

    if (!usable_difference(difference, mod)) {
        return false;
    }
    ref_difference_add(out, a, b, difference, mod);
    return true;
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
