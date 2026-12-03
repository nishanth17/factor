#ifndef FACTOR_ECM_NEON_KERNELS_H
#define FACTOR_ECM_NEON_KERNELS_H
#include <stddef.h>
#include <stdint.h>

#define NEON_ECM_LIMBS 13
#define NEON_ECM_RADIX 26
#define NEON_ECM_MASK ((UINT32_C(1) << NEON_ECM_RADIX) - 1)

/* [digit][curve lane], with disjoint preallocated output; exactly two lanes. */
void neon_ecm_neon_product(uint32_t out[2 * NEON_ECM_LIMBS][2],
                      const uint32_t a[NEON_ECM_LIMBS][2],
                      const uint32_t b[NEON_ECM_LIMBS][2], unsigned limbs);
void neon_ecm_scalar_product(uint32_t out[2 * NEON_ECM_LIMBS][2],
                        const uint32_t a[NEON_ECM_LIMBS][2],
                        const uint32_t b[NEON_ECM_LIMBS][2], unsigned limbs);
uint64_t neon_ecm_consume(uint64_t checksum, uint32_t low0, uint32_t low1,
                      const void *output, size_t bytes);
#endif
