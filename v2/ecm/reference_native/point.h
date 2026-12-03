#ifndef FACTOR_REFERENCE_ECM_POINT_H
#define FACTOR_REFERENCE_ECM_POINT_H

#include <stdint.h>

#include "residue.h"

typedef struct {
    ref_residue x, z;
} ref_point;

typedef struct {
    ref_residue encoded;
    mp_limb_t dyadic_numerator;
} ref_a24;

#ifdef REF_WITH_POLYNOMIAL
typedef struct {
    ref_residue alpha, beta;
} ref_translated_curve;

void ref_translated_multiply(ref_point *out, const ref_point *point, uint32_t scalar,
                              const ref_translated_curve *curve, const ref_modulus *mod);
#endif

void ref_double(ref_point *out, const ref_point *p, const ref_a24 *a24,
                const ref_modulus *mod);
void ref_difference_add(ref_point *out, const ref_point *p, const ref_point *q,
                        const ref_point *difference, const ref_modulus *mod);
void ref_multiply(ref_point *out, const ref_point *p, uint32_t scalar,
                  const ref_a24 *a24, const ref_modulus *mod);
void ref_batch_ladder_bit(ref_point *lower, ref_point *upper, bool set, bool last,
                          const ref_a24 *a24, const ref_modulus *mod);

#endif
