#ifndef FACTOR_REFERENCE_ECM_POINT_H
#define FACTOR_REFERENCE_ECM_POINT_H

#include <stdint.h>

#include "residue.h"

typedef struct {
    ref_residue x, z;
} ref_point;

void ref_double(ref_point *out, const ref_point *p, const ref_residue *a24,
                const ref_modulus *mod);
void ref_difference_add(ref_point *out, const ref_point *p, const ref_point *q,
                        const ref_point *difference, const ref_modulus *mod);
void ref_multiply(ref_point *out, const ref_point *p, uint32_t scalar,
                  const ref_residue *a24, const ref_modulus *mod);

#endif
