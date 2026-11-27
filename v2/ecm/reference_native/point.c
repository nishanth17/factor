#include "chain.h"
#include "prac_residue.h"

#include <string.h>

/* Specialize the hot formulas for each representation at the PRAC
 * entry. Callers of the ordinary ladder continue using canonical inputs. */
#define POINT_INLINE static inline __attribute__((always_inline))

static void point_copy(ref_point *out, const ref_point *p, const ref_modulus *mod)
{
    size_t bytes = (size_t)mod->size * sizeof(mp_limb_t);
    memcpy(out->x.limb, p->x.limb, bytes);
    memcpy(out->z.limb, p->z.limb, bytes);
}

/* Montgomery X:Z doubling uses the squares of X+Z and X-Z.
 * Their difference gives 4*X*Z without multiplying X by Z. The
 * fixed-base dyadic coefficient also has a specialized product. */
POINT_INLINE void double_components(ref_point *out, ref_residue *sum,
                                    ref_residue *difference, const ref_a24 *a24,
                                    const ref_modulus *mod, bool relaxed)
{
    ref_residue delta, mixed;
    prac_square(sum, sum, mod, relaxed);
    prac_square(difference, difference, mod, relaxed);
    prac_sub(&delta, sum, difference, mod, relaxed);
    if (a24->dyadic_numerator) {
        ref_mul_dyadic(&mixed, &delta, a24->dyadic_numerator, mod);
    } else {
        prac_mul(&mixed, &a24->encoded, &delta, mod, relaxed);
    }
    prac_add(&mixed, &mixed, difference, mod, relaxed);

    prac_mul(&out->x, sum, difference, mod, relaxed);
    prac_mul(&out->z, &delta, &mixed, mod, relaxed);
}

POINT_INLINE void double_point(ref_point *out, const ref_point *p,
                               const ref_a24 *a24, const ref_modulus *mod,
                               bool relaxed)
{
    ref_residue sum, difference;
    prac_add(&sum, &p->x, &p->z, mod, relaxed);
    prac_sub(&difference, &p->x, &p->z, mod, relaxed);
    double_components(out, &sum, &difference, a24, mod, relaxed);
}

POINT_INLINE void add_components(ref_point *out, const ref_residue *a,
                                 const ref_residue *b, ref_residue *sum,
                                 ref_residue *delta, const ref_point *difference,
                                 const ref_modulus *mod, bool relaxed)
{
    prac_add(sum, a, b, mod, relaxed);
    prac_sub(delta, a, b, mod, relaxed);
    prac_square(sum, sum, mod, relaxed);
    prac_square(delta, delta, mod, relaxed);

    /* Read both coordinates before publishing, including out == difference. */
    prac_mul(sum, sum, &difference->z, mod, relaxed);
    prac_mul(&out->z, delta, &difference->x, mod, relaxed);
    memcpy(out->x.limb, sum->limb, (size_t)mod->size * sizeof(mp_limb_t));
}

POINT_INLINE void difference_add(ref_point *out, const ref_point *p,
                                 const ref_point *q, const ref_point *difference,
                                 const ref_modulus *mod, bool relaxed)
{
    ref_residue a, b, c, d;
    prac_add(&a, &p->x, &p->z, mod, relaxed);
    prac_sub(&b, &p->x, &p->z, mod, relaxed);
    prac_add(&c, &q->x, &q->z, mod, relaxed);
    prac_sub(&d, &q->x, &q->z, mod, relaxed);
    prac_mul(&a, &a, &d, mod, relaxed);
    prac_mul(&b, &b, &c, mod, relaxed);
    add_components(out, &a, &b, &c, &d, difference, mod, relaxed);
}

POINT_INLINE void ladder_products(const ref_point *twice, const ref_point *total,
                                   ref_residue *sum, ref_residue *delta,
                                   ref_residue *other_sum, ref_residue *other_delta,
                                   const ref_modulus *mod, bool relaxed)
{
    prac_add(sum, &twice->x, &twice->z, mod, relaxed);
    prac_sub(delta, &twice->x, &twice->z, mod, relaxed);
    prac_add(other_sum, &total->x, &total->z, mod, relaxed);
    prac_sub(other_delta, &total->x, &total->z, mod, relaxed);
    prac_mul(other_delta, sum, other_delta, mod, relaxed);
    prac_mul(other_sum, delta, other_sum, mod, relaxed);
}

POINT_INLINE void ladder_step(ref_point *twice, ref_point *total,
                              const ref_point *difference, const ref_a24 *a24,
                              const ref_modulus *mod, bool relaxed)
{
    ref_residue sum, delta, other_sum, other_delta;
    ladder_products(twice, total, &sum, &delta, &other_sum, &other_delta, mod, relaxed);

    /* The two formulas share the doubled point's sum and difference.
     * The differential formula squares the difference of its products,
     * so swapping its input points only negates a value before squaring. */
    double_components(twice, &sum, &delta, a24, mod, relaxed);
    add_components(total, &other_delta, &other_sum, &sum, &delta,
                   difference, mod, relaxed);
}

POINT_INLINE bool usable_difference(const ref_point *point,
                                    const ref_modulus *mod, bool relaxed)
{
    return !prac_zero(&point->x, mod, relaxed) &&
           !prac_zero(&point->z, mod, relaxed);
}

static void swap_slots(ref_point **first, ref_point **second)
{
    ref_point *temporary = *first;
    *first = *second;
    *second = temporary;
}

/* Interpret the two-scalar PRAC reduction using differential additions.
 * A and B may swap without changing the stored X:Z of their difference
 * because the x-coordinate has the same value for P and -P. */
POINT_INLINE bool prac_multiply(ref_point *out, const ref_point *point,
                                const unsigned char *codes, size_t first, size_t count,
                                const ref_a24 *a24, const ref_modulus *mod,
                                bool relaxed, bool packed)
{
    ref_point slots[5];
    ref_point *a = &slots[0], *b = &slots[1], *difference = &slots[2];
    ref_point *temporary = &slots[3], *other = &slots[4];
    double_point(a, point, a24, mod, relaxed);
    point_copy(b, point, mod);
    point_copy(difference, point, mod);

    /* The target scalar is d*A+e*B. The other live register is A-B up
     * to sign, which suffices for the Montgomery x-only formula. */
    for (size_t i = 0; i < count; ++i) {
        unsigned code;
        if (packed) {
            size_t index = first + i;
            unsigned opcode = (codes[index / 2] >> (4 * (index & 1))) & 15u;
            code = (opcode & 7u) | ((opcode & 8u) << 4);
        } else {
            code = codes[i];
        }
        if (code & REF_PRAC_REVERSE) {
            swap_slots(&a, &b);
        }
        switch (code & ~REF_PRAC_REVERSE) {
        case REF_PRAC_ADD:
            if (!usable_difference(difference, mod, relaxed)) return false;
            difference_add(temporary, b, a, difference, mod, relaxed);
            swap_slots(&b, &difference);
            swap_slots(&b, &temporary);
            break;
        case REF_PRAC_THIRDS:
            if (!usable_difference(difference, mod, relaxed) ||
                !usable_difference(a, mod, relaxed) || !usable_difference(b, mod, relaxed)) {
                return false;
            }
            difference_add(temporary, a, b, difference, mod, relaxed);
            difference_add(other, temporary, a, b, mod, relaxed);
            difference_add(b, b, temporary, a, mod, relaxed);
            swap_slots(&a, &other);
            break;
        case REF_PRAC_ADD_DOUBLE_A:
            if (!usable_difference(difference, mod, relaxed)) return false;
            ladder_step(a, b, difference, a24, mod, relaxed);
            break;
        case REF_PRAC_DIFF_DOUBLE_A:
            if (!usable_difference(b, mod, relaxed)) return false;
            ladder_step(a, difference, b, a24, mod, relaxed);
            break;
        case REF_PRAC_TRIPLE_A_DIFF:
            if (!usable_difference(a, mod, relaxed) ||
                !usable_difference(difference, mod, relaxed)) {
                return false;
            }
            double_point(temporary, a, a24, mod, relaxed);
            difference_add(other, a, b, difference, mod, relaxed);
            difference_add(a, temporary, a, a, mod, relaxed);
            difference_add(difference, temporary, other, difference, mod, relaxed);
            swap_slots(&b, &difference);
            break;
        case REF_PRAC_TRIPLE_A_SUM:
            if (!usable_difference(difference, mod, relaxed) ||
                !usable_difference(a, mod, relaxed) || !usable_difference(b, mod, relaxed)) {
                return false;
            }
            difference_add(temporary, a, b, difference, mod, relaxed);
            difference_add(b, temporary, a, b, mod, relaxed);
            double_point(temporary, a, a24, mod, relaxed);
            difference_add(a, temporary, a, a, mod, relaxed);
            break;
        case REF_PRAC_TRIPLE_A_SWAP:
            if (!usable_difference(difference, mod, relaxed) ||
                !usable_difference(a, mod, relaxed) || !usable_difference(b, mod, relaxed)) {
                return false;
            }
            difference_add(temporary, a, b, difference, mod, relaxed);
            difference_add(difference, difference, a, b, mod, relaxed);
            swap_slots(&b, &temporary);
            double_point(temporary, a, a24, mod, relaxed);
            difference_add(a, temporary, a, a, mod, relaxed);
            break;
        case REF_PRAC_DIFF_DOUBLE_B:
            if (!usable_difference(a, mod, relaxed)) return false;
            ladder_step(b, difference, a, a24, mod, relaxed);
            break;
        default:
            return false;
        }
    }

    if (!usable_difference(difference, mod, relaxed)) {
        return false;
    }
    difference_add(out, a, b, difference, mod, relaxed);
    if (relaxed) {
        prac_canonical(&out->x, mod);
        prac_canonical(&out->z, mod);
    }
    return true;
}

void ref_double(ref_point *out, const ref_point *point, const ref_a24 *a24,
                const ref_modulus *mod)
{
    double_point(out, point, a24, mod, false);
}

void ref_difference_add(ref_point *out, const ref_point *p, const ref_point *q,
                        const ref_point *difference, const ref_modulus *mod)
{
    difference_add(out, p, q, difference, mod, false);
}

bool ref_prac_multiply(ref_point *out, const ref_point *point,
                       const unsigned char *codes, size_t count,
                       const ref_a24 *a24, const ref_modulus *mod)
{
    if (mod->prac_headroom && !a24->dyadic_numerator) {
        return prac_multiply(out, point, codes, 0, count, a24, mod, true, false);
    }
    return prac_multiply(out, point, codes, 0, count, a24, mod, false, false);
}

bool ref_prac_multiply_packed(ref_point *out, const ref_point *point,
                              const unsigned char *programs, size_t first,
                              size_t count, const ref_a24 *a24,
                              const ref_modulus *mod)
{
    if (mod->prac_headroom && !a24->dyadic_numerator) {
        return prac_multiply(out, point, programs, first, count, a24, mod, true, true);
    }
    return prac_multiply(out, point, programs, first, count, a24, mod, false, true);
}

#undef POINT_INLINE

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
    ladder_products(twice, total, &sum, &delta, &other_sum, &other_delta, mod, false);
    if (!last) {
        double_components(twice, &sum, &delta, a24, mod, false);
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
            ladder_step(&upper, &lower, p, a24, mod, false);
        } else {
            ladder_step(&lower, &upper, p, a24, mod, false);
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
