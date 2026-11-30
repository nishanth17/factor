#ifndef FACTOR_REFERENCE_ECM_RESIDUE_H
#define FACTOR_REFERENCE_ECM_RESIDUE_H

#include <stdbool.h>
#include <gmp.h>

#define ECM_REF_MAX_LIMBS 16

typedef struct {
    mp_limb_t limb[ECM_REF_MAX_LIMBS];
} ref_residue;

typedef struct {
    mp_size_t size;
    mp_limb_t negative_inverse;
    ref_residue n;
    ref_residue r_squared;
    ref_residue one, twice_n;
    bool prac_headroom;
} ref_modulus;

/* Operands are below N. Arithmetic permits either input to alias the result.
 * Only the first mod->size limbs are part of a residue. */
bool ref_modulus_init(ref_modulus *mod, mpz_srcptr n);
/* Point callers share one radix during setup, stage one and reseeding.
 * Polynomial CRT keeps the normalized-width initializer above. */
#ifdef REF_PADDED_POINT_RADIX
bool ref_point_modulus_init(ref_modulus *mod, mpz_srcptr n);
#else
#define ref_point_modulus_init ref_modulus_init
#endif
bool ref_encode(ref_residue *out, mpz_srcptr value, const ref_modulus *mod);
void ref_decode(mpz_ptr out, const ref_residue *value, const ref_modulus *mod);
void ref_gcd(mpz_ptr out, const ref_residue *value, mpz_srcptr n,
             const ref_modulus *mod);
void ref_add(ref_residue *out, const ref_residue *a, const ref_residue *b,
             const ref_modulus *mod);
void ref_sub(ref_residue *out, const ref_residue *a, const ref_residue *b,
             const ref_modulus *mod);
void ref_mul(ref_residue *out, const ref_residue *a, const ref_residue *b,
             const ref_modulus *mod);
void ref_square(ref_residue *out, const ref_residue *a, const ref_modulus *mod);
void ref_mul_dyadic(ref_residue *out, const ref_residue *a, mp_limb_t numerator,
                    const ref_modulus *mod);

#endif
