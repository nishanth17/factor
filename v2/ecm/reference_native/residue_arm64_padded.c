/* Build the portable residue operations with private multiply and square
 * entries. This lets the opt-in image reuse the GMP fallback and modulus
 * setup without changing the source identity of existing images. */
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

void ref_padded_canonical4_arm64(mp_limb_t *out, const mp_limb_t *a,
                               const mp_limb_t *b, const mp_limb_t *n,
                               mp_limb_t negative_inverse);

/* Canonical inputs have a zero fifth word as well as a zero modulus word.
 * The specialized product cancels all five radix digits and reduces before
 * exposing the result to callers of the ordinary residue API. */
void ref_mul(ref_residue *out, const ref_residue *a, const ref_residue *b,
             const ref_modulus *mod)
{
    if (mod->size == 5 && !mod->n.limb[4]) {
        ref_padded_canonical4_arm64(out->limb, a->limb, b->limb, mod->n.limb,
                                    mod->negative_inverse);
    } else {
        portable_mul(out, a, b, mod);
    }
}

void ref_square(ref_residue *out, const ref_residue *a, const ref_modulus *mod)
{
    if (mod->size == 5 && !mod->n.limb[4]) {
        ref_padded_canonical4_arm64(out->limb, a->limb, a->limb, mod->n.limb,
                                    mod->negative_inverse);
    } else {
        portable_square(out, a, mod);
    }
}
