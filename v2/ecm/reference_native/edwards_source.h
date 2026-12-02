#ifndef FACTOR_REFERENCE_ECM_EDWARDS_SOURCE_H
#define FACTOR_REFERENCE_ECM_EDWARDS_SOURCE_H

#include "team.h"

typedef struct ref_edwards_source ref_edwards_source;

unsigned ref_edwards_source_abi(void);

/* Records contain (d, a, X, Y, Z) as five canonical big-endian fields
 * of the modulus width. The caller establishes point provenance.
 * Keep both the source and its immutable records alive until drain or
 * abandonment. On resume, pass just the unsearched record suffix. */
int ref_edwards_batch_begin(ref_edwards_source **out, ref_batch *batch,
    const ref_plan *plan, const unsigned char *n, size_t width,
    const unsigned char *records, size_t bytes, size_t count);
int ref_edwards_team_begin(ref_edwards_source **out, ref_team *team,
    const ref_plan *plan, const unsigned char *n, size_t width,
    const unsigned char *records, size_t bytes, size_t count);
void ref_edwards_source_destroy(ref_edwards_source *source);

#endif
