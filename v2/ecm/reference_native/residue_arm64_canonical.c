/* Reuse the portable modulus setup, addition and recovery operations in
 * this image. Keep the ordinary image's sources and build identity. */
#include "prac_residue.h"

static void portable_mul(ref_residue *out, const ref_residue *a,
                         const ref_residue *b, const ref_modulus *mod);
static void portable_square(ref_residue *out, const ref_residue *a,
                            const ref_modulus *mod);

#define ref_mul portable_mul
#define ref_square portable_square
#include "residue.c"
#undef ref_square
#undef ref_mul

static bool canonical_four_limb_product(ref_residue *out, const ref_residue *a,
                                        const ref_residue *b,
                                        const ref_modulus *mod)
{
    if (mod->size != 4 || !mod->prac_headroom) {
        return false;
    }

    /* The existing integrated PRAC rows support N < R/16. Canonical
     * inputs satisfy their operand bound, and the quotient is below
     * 2*N. Restore the canonical range before exposing it to callers. */
    ref_prac_mul4_arm64(out->limb, a->limb, b->limb, mod->n.limb,
                        mod->negative_inverse);
    canonical(out, out->limb, 0, mod);
    return true;
}

void ref_mul(ref_residue *out, const ref_residue *a, const ref_residue *b,
             const ref_modulus *mod)
{
    if (!canonical_four_limb_product(out, a, b, mod)) {
        portable_mul(out, a, b, mod);
    }
}

void ref_square(ref_residue *out, const ref_residue *a, const ref_modulus *mod)
{
    if (!canonical_four_limb_product(out, a, a, mod)) {
        portable_square(out, a, mod);
    }
}
