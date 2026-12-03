#ifndef FACTOR_REFERENCE_ECM_F2_SOURCE_H
#define FACTOR_REFERENCE_ECM_F2_SOURCE_H

#include "team.h"

typedef struct ref_f2_source ref_f2_source;

typedef enum {
    REF_F2_SUYAMA11_QUOTIENT = 0,
    REF_F2_GKL4_QUOTIENT = 1,
    REF_F2_CD = 2,
} ref_f2_family;

typedef struct {
    uint64_t work, replay_actions, duplicates;
} ref_f2_source_progress;

unsigned ref_f2_source_abi(void);
/* Bind an odd modulus, a 32-bit affine parameter permutation and a finite
 * attempt count. Setting prefix rebuilds curve-package setup and
 * duplicate state as paid batch actions before searching the suffix. The
 * caller owns the source on success and must drain or abandon the batch
 * before destroying it. */
int ref_f2_source_begin(ref_f2_source **out, ref_batch *batch, const ref_plan *plan,
                        const unsigned char *n, size_t width, ref_f2_family family,
                        uint32_t offset, uint32_t stride, size_t count, size_t prefix);
int ref_f2_team_begin(ref_f2_source **out, ref_team *team, const ref_plan *plan,
                     const unsigned char *n, size_t width, ref_f2_family family,
                     uint32_t offset, uint32_t stride, size_t count, size_t prefix);
void ref_f2_source_destroy(ref_f2_source *source);
void ref_f2_source_read(const ref_f2_source *source, ref_f2_source_progress *progress);

#endif
