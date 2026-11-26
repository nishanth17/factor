#ifndef FACTOR_REFERENCE_ECM_CURVE_H
#define FACTOR_REFERENCE_ECM_CURVE_H

#include <stdatomic.h>

#include "plan.h"
#include "point.h"

#define REF_WHEEL 210u
#define REF_GCD_BATCH 128u
#define REF_GIANT_BLOCK 32u
#define REF_ONE_GROUP 32u

typedef enum {
    REF_SETUP,
    REF_ONE,
    REF_ONE_RECOVERY,
    REF_TWO_SETUP,
    REF_TWO,
    REF_TWO_RECOVERY,
} ref_phase;

struct ref_batch {
    const ref_plan *plan;
    ref_progress progress;
    ref_status status;
    ref_phase phase;
    atomic_bool cancelled;
    ref_modulus mod;
    mpz_t n, factor, scratch[6];
    uint64_t sigmas[REF_MAX_CURVES];
    size_t curve_count;
    size_t position, group_start, group_end, term_count, recovery;
    uint32_t recovery_power, center, giant_first;
    unsigned giant_count;
    bool two_ready, saturated, direct;
    ref_residue a24, terms[REF_GCD_BATCH], product;
    ref_point point, previous, step, giant;
    ref_point saved, baby[REF_WHEEL / 2 + 1], giants[REF_GIANT_BLOCK];
};

void ref_curve_action(ref_batch *batch);

#endif
