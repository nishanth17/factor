#ifndef FACTOR_REFERENCE_ECM_CHAIN_H
#define FACTOR_REFERENCE_ECM_CHAIN_H

#include "point.h"

typedef enum {
    REF_PRAC_ADD,
    REF_PRAC_THIRDS,
    REF_PRAC_ADD_DOUBLE_A,
    REF_PRAC_DIFF_DOUBLE_A,
    REF_PRAC_TRIPLE_A_DIFF,
    REF_PRAC_TRIPLE_A_SUM,
    REF_PRAC_TRIPLE_A_SWAP,
    REF_PRAC_DIFF_DOUBLE_B,
} ref_prac_rule;

#define REF_PRAC_REVERSE 128u
#define REF_PRAC_MAX 48u

/* Pass the known prime base of a prime power, or zero for a general scalar.
 * Return zero when the existing ladder is cheaper or the chain is invalid. */
unsigned ref_prac_compile(uint32_t scalar, uint32_t prime,
                          unsigned char output[REF_PRAC_MAX]);

/* The input and output may alias. An exceptional difference requests the
 * original ladder and leaves the output untouched for that retry. */
bool ref_prac_multiply(ref_point *out, const ref_point *point,
                       const unsigned char *codes, size_t count,
                       const ref_a24 *a24, const ref_modulus *mod);

/* Run one program from the plan's packed opcode stream. */
bool ref_prac_multiply_packed(ref_point *out, const ref_point *point,
                              const unsigned char *programs, size_t first,
                              size_t count, const ref_a24 *a24,
                              const ref_modulus *mod);

#ifdef REF_WITH_POLYNOMIAL
bool ref_translated_prac_packed(ref_point *out, const ref_point *point,
                                const unsigned char *programs, size_t first,
                                size_t count, const ref_translated_curve *curve,
                                const ref_modulus *mod);
#endif

#endif
