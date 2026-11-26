#ifndef FACTOR_REFERENCE_ECM_H
#define FACTOR_REFERENCE_ECM_H

#include <stddef.h>
#include <stdint.h>
#include <gmp.h>

typedef struct ref_plan ref_plan;
typedef struct ref_batch ref_batch;

typedef enum {
    REF_ECM_ERROR = -1,
    REF_ECM_CANCELLED = -2,
    REF_ECM_MORE = 0,
    REF_ECM_MISS = 1,
    REF_ECM_FACTOR = 2,
} ref_status;

typedef struct {
    uint64_t actions;
    uint64_t completed;
    uint64_t saturated;
    uint64_t outcome_curve;
    unsigned factor_stage;
} ref_progress;

/* Plans are immutable and shareable. The caller owns the plan and must keep
 * it alive through every bound batch. Each batch has one execution owner.
 * Only cancel may run concurrently with a live step. */
ref_plan *ref_plan_create(uint32_t b1, uint32_t b2);
void ref_plan_destroy(ref_plan *plan);
ref_batch *ref_batch_create(void);
void ref_batch_destroy(ref_batch *batch);

/* Begin copies N and the sigma stream. Resume passes the unsearched suffix.
 * All consumed work, including an incomplete curve, must be charged to the
 * caller. Point and modulus scratch never crosses the durable boundary. */
int ref_batch_begin(ref_batch *batch, const ref_plan *plan, mpz_srcptr n,
                    const uint64_t *sigmas, size_t count);
ref_status ref_batch_step(ref_batch *batch, unsigned actions, unsigned millis,
                          ref_progress *progress);
void ref_batch_cancel(ref_batch *batch);
/* Discard a drained batch while retaining reusable allocation. */
void ref_batch_abandon(ref_batch *batch);
int ref_batch_factor(const ref_batch *batch, mpz_ptr out);
int ref_batch_stage_one(const ref_batch *batch, mpz_ptr x, mpz_ptr z,
                        mpz_ptr a24);

#endif
