#ifndef FACTOR_REFERENCE_ECM_PRAC_RESIDUE_H
#define FACTOR_REFERENCE_ECM_PRAC_RESIDUE_H

#include "reduction.h"

#include <string.h>

#ifdef REF_ARM64_PRAC
void ref_prac_mul4_arm64(mp_limb_t *out, const mp_limb_t *a,
                         const mp_limb_t *b, const mp_limb_t *modulus,
                         mp_limb_t negative_inverse);
void ref_prac_mul5_arm64(mp_limb_t *out, const mp_limb_t *a,
                         const mp_limb_t *b, const mp_limb_t *modulus,
                         mp_limb_t negative_inverse);
void ref_prac_mul6_arm64(mp_limb_t *out, const mp_limb_t *a,
                         const mp_limb_t *b, const mp_limb_t *modulus,
                         mp_limb_t negative_inverse);

static inline bool prac_mul_arm64(ref_residue *out, const ref_residue *a,
                                  const ref_residue *b, const ref_modulus *mod)
{
    if (mod->size == 5) {
        ref_prac_mul5_arm64(out->limb, a->limb, b->limb, mod->n.limb,
                            mod->negative_inverse);
    } else if (mod->size == 4) {
        ref_prac_mul4_arm64(out->limb, a->limb, b->limb, mod->n.limb,
                            mod->negative_inverse);
    } else if (mod->size == 6) {
        ref_prac_mul6_arm64(out->limb, a->limb, b->limb, mod->n.limb,
                            mod->negative_inverse);
    } else {
        return false;
    }
    return true;
}
#endif

/* Only the internal PRAC formulas use this redundant representation.
 * Under N < R/16, addition of two reduced coordinates is below 4*N,
 * and a product of two such operands is below 16*N^2. Cancelling the
 * lower words then leaves a result below 2*N. */
static inline void prac_add(ref_residue *out, const ref_residue *a,
                            const ref_residue *b, const ref_modulus *mod,
                            bool relaxed)
{
    if (relaxed) mpn_add_n(out->limb, a->limb, b->limb, mod->size);
    else ref_add(out, a, b, mod);
}

static inline void prac_sub(ref_residue *out, const ref_residue *a,
                            const ref_residue *b, const ref_modulus *mod,
                            bool relaxed)
{
    if (!relaxed) {
        ref_sub(out, a, b, mod);
    } else if (mpn_sub_n(out->limb, a->limb, b->limb, mod->size)) {
        mpn_add_n(out->limb, out->limb, mod->twice_n.limb, mod->size);
    }
}

/* Separate the portable scratch frame from the ARM64 dispatch. The small
 * dispatch can tail-call either the integrated kernel or the GMP path. */
#ifdef REF_ARM64_PRAC
#define REF_PRAC_DISPATCH static __attribute__((noinline, unused))
#else
#define REF_PRAC_DISPATCH static inline
#endif

REF_PRAC_DISPATCH void prac_mul_relaxed_gmp(
    ref_residue *out, const ref_residue *a, const ref_residue *b,
    const ref_modulus *mod)
{
    mp_limb_t words[2 * ECM_REF_MAX_LIMBS + 1];
    mpn_mul_n(words, a->limb, b->limb, mod->size);
    ref_reduce_product(words, mod);
    memcpy(out->limb, words + mod->size, (size_t)mod->size * sizeof(*words));
}

REF_PRAC_DISPATCH void prac_mul(ref_residue *out, const ref_residue *a,
                              const ref_residue *b, const ref_modulus *mod,
                              bool relaxed)
{
    if (!relaxed) {
        ref_mul(out, a, b, mod);
        return;
    }

#ifdef REF_ARM64_PRAC
    if (prac_mul_arm64(out, a, b, mod)) return;
#endif

    prac_mul_relaxed_gmp(out, a, b, mod);
}

REF_PRAC_DISPATCH void prac_square_relaxed_gmp(
    ref_residue *out, const ref_residue *a, const ref_modulus *mod)
{
    mp_limb_t words[2 * ECM_REF_MAX_LIMBS + 1];
    mpn_sqr(words, a->limb, mod->size);
    ref_reduce_product(words, mod);
    memcpy(out->limb, words + mod->size, (size_t)mod->size * sizeof(*words));
}

REF_PRAC_DISPATCH void prac_square(ref_residue *out, const ref_residue *a,
                                 const ref_modulus *mod, bool relaxed)
{
    if (!relaxed) {
        ref_square(out, a, mod);
        return;
    }

#ifdef REF_ARM64_PRAC
    /* Even with the repeated cross products, the integrated kernel saves
     * the separate GMP square's temporary product and reduction pass. */
    if (prac_mul_arm64(out, a, a, mod)) return;
#endif

    prac_square_relaxed_gmp(out, a, mod);
}

#ifdef REF_ARM64_PRAC
void ref_prac_addsub4_arm64(mp_limb_t *sum, mp_limb_t *difference,
                            const mp_limb_t *a, const mp_limb_t *b,
                            const mp_limb_t *twice_n);
void ref_prac_addsub5_arm64(mp_limb_t *sum, mp_limb_t *difference,
                            const mp_limb_t *a, const mp_limb_t *b,
                            const mp_limb_t *twice_n);
void ref_prac_addsub6_arm64(mp_limb_t *sum, mp_limb_t *difference,
                            const mp_limb_t *a, const mp_limb_t *b,
                            const mp_limb_t *twice_n);

/* Isolate the two GMP calls so the fast width dispatch can tail-branch
 * without saving the sibling output and inputs in a stack frame. */
REF_PRAC_DISPATCH void prac_addsub_gmp(ref_residue *sum,
                                     ref_residue *difference,
                                     const ref_residue *a, const ref_residue *b,
                                     const ref_modulus *mod)
{
    prac_add(sum, a, b, mod, true);
    prac_sub(difference, a, b, mod, true);
}

REF_PRAC_DISPATCH void prac_addsub_arm64(ref_residue *sum, ref_residue *difference,
                                       const ref_residue *a, const ref_residue *b,
                                       const ref_modulus *mod)
{
    switch (mod->size) {
        case 5:
            ref_prac_addsub5_arm64(sum->limb, difference->limb,
                a->limb, b->limb, mod->twice_n.limb);
            return;
        case 4:
            ref_prac_addsub4_arm64(sum->limb, difference->limb,
                a->limb, b->limb, mod->twice_n.limb);
            return;
        case 6:
            ref_prac_addsub6_arm64(sum->limb, difference->limb,
                a->limb, b->limb, mod->twice_n.limb);
            return;
        default:
            prac_addsub_gmp(sum, difference, a, b, mod);
    }
}
#endif

/* Both inputs are below 2*N. The sum is below 4*N and the corrected
 * difference is below 2*N. Point formulas provide distinct scratch
 * outputs that do not alias the inputs. */
static inline __attribute__((always_inline)) void prac_addsub(
    ref_residue *sum, ref_residue *difference, const ref_residue *a,
    const ref_residue *b, const ref_modulus *mod, bool relaxed)
{
#ifdef REF_ARM64_PRAC
    if (relaxed) {
        prac_addsub_arm64(sum, difference, a, b, mod);
        return;
    }
#endif
    prac_add(sum, a, b, mod, relaxed);
    prac_sub(difference, a, b, mod, relaxed);
}

#undef REF_PRAC_DISPATCH

static inline bool prac_zero(const ref_residue *value, const ref_modulus *mod,
                             bool relaxed)
{
    if (!relaxed) return mpn_zero_p(value->limb, mod->size);

    /* Optimistic low-word checks avoid scanning usual nonzero coordinates.
     * A coordinate below 2*N has only two possible encodings of zero. */
    mp_limb_t first = value->limb[0];
    if (!first) return mpn_zero_p(value->limb, mod->size);
    return first == mod->n.limb[0] &&
           mpn_cmp(value->limb, mod->n.limb, mod->size) == 0;
}

static inline void prac_canonical(ref_residue *value, const ref_modulus *mod)
{
    if (mpn_cmp(value->limb, mod->n.limb, mod->size) >= 0) {
        mpn_sub_n(value->limb, value->limb, mod->n.limb, mod->size);
    }
}

#endif
