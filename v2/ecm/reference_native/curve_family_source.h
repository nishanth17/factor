#ifndef FACTOR_REFERENCE_ECM_CURVE_FAMILY_SOURCE_H
#define FACTOR_REFERENCE_ECM_CURVE_FAMILY_SOURCE_H

#include "team.h"

typedef struct ref_curve_family_source ref_curve_family_source;

typedef enum {
    REF_CURVE_FAMILY_SUYAMA11_QUOTIENT = 0,
    REF_CURVE_FAMILY_GKL4_QUOTIENT = 1,
    REF_CURVE_FAMILY_CD = 2,
} ref_source_family;

typedef struct {
    uint64_t work, replay_actions, duplicates;
} ref_curve_family_source_progress;

unsigned ref_curve_family_source_abi(void);
/* Bind an odd modulus, a 32-bit affine parameter permutation and a finite
 * attempt count. Setting prefix rebuilds curve-package setup and
 * duplicate state as paid batch actions before searching the suffix. The
 * caller owns the source on success and must drain or abandon the batch
 * before destroying it. */
int ref_curve_family_source_begin(ref_curve_family_source **out, ref_batch *batch, const ref_plan *plan,
                        const unsigned char *n, size_t width, ref_source_family family,
                        uint32_t offset, uint32_t stride, size_t count, size_t prefix);
int ref_curve_family_team_begin(ref_curve_family_source **out, ref_team *team, const ref_plan *plan,
                     const unsigned char *n, size_t width, ref_source_family family,
                     uint32_t offset, uint32_t stride, size_t count, size_t prefix);
void ref_curve_family_source_destroy(ref_curve_family_source *source);
void ref_curve_family_source_read(const ref_curve_family_source *source, ref_curve_family_source_progress *progress);

#endif
