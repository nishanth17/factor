#ifndef FACTOR_REFERENCE_ECM_TRANSPORT_H
#define FACTOR_REFERENCE_ECM_TRANSPORT_H

#include "ecm.h"

#define REF_INTEGER_BYTES 128u

unsigned ref_abi(void);
const char *ref_gmp_version(void);
int ref_batch_begin_bytes(ref_batch *batch, const ref_plan *plan,
                          const unsigned char *n, size_t nbytes,
                          const uint64_t *sigmas, size_t count);
/* The supplied record contains N, X, Z and a24 at the same width. */
int ref_batch_begin_mapped_bytes(ref_batch *batch, const ref_plan *plan,
                                 const unsigned char *record, size_t width);
/* The source transport imports only the modulus. Points stay in C. */
int ref_batch_begin_source_bytes(ref_batch *batch, const ref_plan *plan,
    const unsigned char *n, size_t width, ref_curve_source source, void *opaque,
    size_t count);
/* Factor output uses minimal big endian. Zero means there is no factor. */
size_t ref_batch_factor_bytes(const ref_batch *batch,
                              unsigned char out[REF_INTEGER_BYTES]);

#endif
