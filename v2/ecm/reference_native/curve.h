#ifndef FACTOR_REFERENCE_ECM_CURVE_H
#define FACTOR_REFERENCE_ECM_CURVE_H

#include <stdatomic.h>

#include "plan.h"
#include "point.h"

#define REF_GCD_BATCH 128u
#define REF_GIANT_BLOCK 32u
#define REF_ONE_GROUP 32u
#define REF_LADDER_BITS 32u

typedef enum {
    REF_SETUP,
    REF_SETUP_MAPPED,
    REF_SETUP_SOURCE,
    REF_ONE,
    REF_ONE_LADDER_RETRY,
    REF_ONE_RECOVERY,
    REF_ONE_BATCH,
    REF_TWO_SETUP,
    REF_TWO_POLYNOMIAL,
    REF_TWO,
    REF_TWO_RECOVERY,
} ref_phase;

struct ref_batch {
    const ref_plan *plan;
    ref_progress progress;
    ref_status status;
    ref_phase phase;
    atomic_bool cancelled;
    struct polynomial_context *wide;
    struct polynomial_rns_tables *rns_tables;
    unsigned wide_codec;
    bool wide_custom;
#ifdef REF_WITH_POLYNOMIAL
    ref_translated_source translated_source;
    ref_translated_curve translated;
#endif
    ref_poll poll;
    void *poll_data;
    ref_curve_source source;
    void *source_data;
    size_t source_offset;
    ref_modulus mod;
    mpz_t n, factor, scratch[6];
    size_t sigma_capacity, curve_count, baby_capacity;
    size_t position, group_start, group_end, term_count, recovery;
    uint32_t recovery_power, center, giant_first;
    unsigned giant_count;
    bool two_ready, saturated, direct;
    ref_a24 a24;
    ref_residue terms[REF_GCD_BATCH], product;
    ref_point point, previous, step, giant;
    ref_point *baby, *expanded_baby;
    ref_point saved, small_baby[REF_WHEEL / 2 + 1], giants[REF_GIANT_BLOCK];
    uint64_t sigmas[];
};

ref_batch *ref_batch_create_capacity(size_t capacity);
int ref_batch_reserve_babies(ref_batch *batch, const ref_plan *plan);
bool ref_mapped_valid(mpz_srcptr n, mpz_srcptr x, mpz_srcptr z, mpz_srcptr a24);
bool ref_mapped_encode(ref_batch *batch, mpz_srcptr x, mpz_srcptr z, mpz_srcptr a24);
/* Returns 0 for a coefficient, 1 for a proper factor, -1 for saturation,
 * or -2 for a checked conversion failure. */
int ref_batch_2_coefficient(ref_batch *batch, uint64_t sigma, ref_residue *d);
void ref_curve_action(ref_batch *batch);
ref_status ref_batch_step_prac_grant(ref_batch *batch, unsigned actions,
                                     unsigned millis, ref_progress *progress);
#ifdef REF_WITH_POLYNOMIAL
ref_status ref_wide_begin(ref_batch *batch);
ref_status ref_wide_step(ref_batch *batch);
bool ref_wide_matches(const ref_batch *batch, const ref_plan *plan);
void ref_wide_release(ref_batch *batch);
#endif

#endif
