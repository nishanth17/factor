#include "point.h"

#include <string.h>

static void point_copy(ref_point *out, const ref_point *p, const ref_modulus *mod)
{
    size_t bytes = (size_t)mod->size * sizeof(mp_limb_t);
    memcpy(out->x.limb, p->x.limb, bytes);
    memcpy(out->z.limb, p->z.limb, bytes);
}

void ref_double(ref_point *out, const ref_point *p, const ref_residue *a24,
                const ref_modulus *mod)
{
    ref_residue sum, difference, delta, mixed;
    ref_add(&sum, &p->x, &p->z, mod);
    ref_sub(&difference, &p->x, &p->z, mod);
    ref_square(&sum, &sum, mod);
    ref_square(&difference, &difference, mod);
    ref_sub(&delta, &sum, &difference, mod);
    ref_mul(&mixed, a24, &delta, mod);
    ref_add(&mixed, &mixed, &difference, mod);

    ref_mul(&out->x, &sum, &difference, mod);
    ref_mul(&out->z, &delta, &mixed, mod);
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
    ref_add(&c, &a, &b, mod);
    ref_sub(&d, &a, &b, mod);
    ref_square(&c, &c, mod);
    ref_square(&d, &d, mod);

    /* Read both coordinates before publishing, including out == difference. */
    ref_mul(&c, &c, &difference->z, mod);
    ref_mul(&out->z, &d, &difference->x, mod);
    memcpy(out->x.limb, c.limb, (size_t)mod->size * sizeof(mp_limb_t));
}

void ref_multiply(ref_point *out, const ref_point *p, uint32_t scalar,
                  const ref_residue *a24, const ref_modulus *mod)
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
            ref_difference_add(&lower, &lower, &upper, p, mod);
            ref_double(&upper, &upper, a24, mod);
        } else {
            ref_difference_add(&upper, &lower, &upper, p, mod);
            ref_double(&lower, &lower, a24, mod);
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
