#ifndef FACTOR_REFERENCE_ECM_SHORT4_H
#define FACTOR_REFERENCE_ECM_SHORT4_H

/* The optional image reuses the older translation units. These private
 * entry points change only that build's point binding and action dispatch. */
#ifndef __ASSEMBLER__
#ifdef __APPLE__
#define _DARWIN_C_SOURCE
#endif
#include "curve.h"

bool ref_short4_point_modulus_init(ref_modulus *mod, mpz_srcptr n);
void ref_short4_curve_action(ref_batch *batch);

#undef ref_point_modulus_init
#define ref_point_modulus_init ref_short4_point_modulus_init
#define ref_curve_action ref_short4_curve_action
#endif

#endif
