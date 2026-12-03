#ifndef FACTOR_REFERENCE_ECM_REDUCTION_H
#define FACTOR_REFERENCE_ECM_REDUCTION_H

#include "residue.h"

/* Add q*N for q < R to zero the lower k words. The upper words then
 * contain the Montgomery quotient, with one extra word for its carry. */
static inline void ref_reduce_product(mp_limb_t *product, const ref_modulus *mod)
{
    mp_size_t k = mod->size;
    product[2 * k] = 0;
    for (mp_size_t i = 0; i < k; ++i) {
        mp_limb_t q = product[i] * mod->negative_inverse;
        mp_limb_t carry = mpn_addmul_1(product + i, mod->n.limb, k, q);
        mp_limb_t *upper = product + i + k;
        mpn_add_1(upper, upper, k - i + 1, carry);
    }
}

#endif
