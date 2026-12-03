#ifndef FACTOR_REFERENCE_ECM_REPACKED630_H
#define FACTOR_REFERENCE_ECM_REPACKED630_H

#include "plan.h"

/* Ordinary paired records need only a prime below REF_MAX_B2 and
 * the top reflection bit. The first prepared record also tags its plan. */
#define REF_REPACKED_LAYOUT UINT32_C(0x20000000)
#define REF_REPACKED_LOWER UINT32_C(0x40000000)
#define REF_REPACKED_UPPER UINT32_C(0x80000000)
#define REF_REPACKED_WHEEL 630u
#define REF_REPACKED_SPAN 945u
#define REF_REPACKED_BABIES 216u

static inline bool ref_is_repacked(const ref_plan *plan)
{
    return plan->two_count && (plan->two[0] & REF_REPACKED_LAYOUT);
}

static inline uint32_t ref_repacked_center(uint32_t term)
{
    return ((term >> 12) & 65535u) * REF_REPACKED_WHEEL;
}

static inline unsigned ref_repacked_offset(uint32_t term)
{
    return term & 4095u;
}

void ref_repacked630_curve_action(ref_batch *batch);

#endif
