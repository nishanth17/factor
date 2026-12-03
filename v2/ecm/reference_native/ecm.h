#ifndef FACTOR_REFERENCE_ECM_H
#define FACTOR_REFERENCE_ECM_H

#include <stddef.h>
#include <stdint.h>
#include <gmp.h>

typedef struct ref_plan ref_plan;
typedef struct ref_batch ref_batch;
struct polynomial_options;
typedef int (*ref_poll)(void *opaque);

typedef enum {
    REF_ECM_ALLOCATION = -3,
    REF_ECM_ERROR = -1,
    REF_ECM_CANCELLED = -2,
    REF_ECM_MORE = 0,
    REF_ECM_MISS = 1,
    REF_ECM_FACTOR = 2,
} ref_status;

typedef enum {
    REF_SOURCE_ERROR = -1,
    REF_SOURCE_CANCELLED = -2,
    REF_SOURCE_ALLOCATION = -3,
    REF_SOURCE_PENDING = 0,
    REF_SOURCE_CURVE,
    REF_SOURCE_FACTOR,
    REF_SOURCE_SKIP,
    REF_SOURCE_SATURATED,
} ref_source_status;

/* Supply one bounded action of curve setup. PENDING repeats the same index.
 * CURVE publishes canonical X, Z and a24. FACTOR publishes a proper divisor
 * of N. SKIP and SATURATED settle the attempt without a curve. The output
 * integers are batch scratch and may only be accessed during the call. */
typedef ref_source_status (*ref_curve_source)(void *opaque, size_t index,
    mpz_ptr x, mpz_ptr z, mpz_ptr a24, mpz_ptr factor);

/* Same source protocol, with canonical X, Z, alpha and beta in the
 * two-torsion chart y² = x(x² + alpha*x + beta). */
typedef ref_source_status (*ref_translated_source)(void *opaque, size_t index,
    mpz_ptr x, mpz_ptr z, mpz_ptr alpha, mpz_ptr beta, mpz_ptr factor);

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
/* Select a paired continuation cell of 210, 630 or 2310. */
ref_plan *ref_plan_create_paired(uint32_t b1, uint32_t b2, uint32_t wheel);
/* The optional polynomial build covers explicit wider bounds on scalar or
 * pthread owners. Each lane owns its continuation state. A cooperative
 * stop retains incurred work and the completed curve prefix. */
unsigned ref_wide_supported(void);
/* Codec bits denote packed transports and optional root kernels. */
unsigned ref_wide_codecs(void);
int ref_wide_geometry(uint32_t b1, uint32_t b2, uint32_t wheel, uint32_t block);
ref_plan *ref_plan_create_wide(uint32_t b1, uint32_t b2,
                              uint32_t wheel, uint32_t block);
ref_plan *ref_plan_create_wide_codec(uint32_t b1, uint32_t b2,
                                    uint32_t wheel, uint32_t block,
                                    unsigned codec);
/* Batch-square curves use 6 <= sigma < 2^32. A zero wheel selects paired
 * continuation and requires a zero block and codec. */
ref_plan *ref_plan_create_batch_square(uint32_t b1, uint32_t b2,
                                      uint32_t wheel, uint32_t block,
                                      unsigned codec);
ref_plan *ref_plan_create_batch_ladder(uint32_t b1, uint32_t b2,
                                      uint32_t wheel, uint32_t block,
                                      unsigned codec);
/* Batch parameter 2 uses the fixed-point ladder when ladder is 1. */
ref_plan *ref_plan_create_batch_2(uint32_t b1, uint32_t b2,
                                 uint32_t wheel, uint32_t block,
                                 unsigned codec, unsigned ladder);
ref_plan *ref_plan_create_prac(uint32_t b1, uint32_t b2, uint32_t paired_wheel,
                               uint32_t polynomial_wheel, uint32_t block,
                               unsigned codec);
/* Explicit cubic Dickson continuation for Suyama curves. The wheel
 * must be a multiple of 210. Select the PRAC stage-one program with prac=1. */
ref_plan *ref_plan_create_dickson3(uint32_t b1, uint32_t b2, uint32_t wheel,
                                  uint32_t block, unsigned codec, unsigned prac);
/* Explicit square continuation for Montgomery points. The wheel must
 * be divisible by 210 and coprime to 13. */
ref_plan *ref_plan_create_square13(uint32_t b1, uint32_t b2, uint32_t wheel,
                                  uint32_t block, unsigned codec, unsigned prac);
/* Polynomial builds expose the existing polynomial settings. Configure a
 * plan at most once before publishing it to a batch or worker team. */
int ref_plan_wide_defaults(const ref_plan *plan, struct polynomial_options *options);
int ref_plan_set_wide_options(ref_plan *plan, const struct polynomial_options *options);
void ref_plan_destroy(ref_plan *plan);
ref_batch *ref_batch_create(void);
void ref_batch_destroy(ref_batch *batch);
int ref_batch_set_poll(ref_batch *batch, ref_poll poll, void *opaque);
uint64_t ref_batch_wide_work(const ref_batch *batch);

/* Begin copies N and the sigma stream. Resume passes the unsearched suffix.
 * All consumed work, including an incomplete curve, must be charged to the
 * caller. Point and modulus scratch never crosses the durable boundary. */
int ref_batch_begin(ref_batch *batch, const ref_plan *plan, mpz_srcptr n,
                    const uint64_t *sigmas, size_t count);
/* Start one supplied Montgomery curve with the ordinary prime-power plan.
 * The caller owns point provenance. Setup checks canonical inputs, units
 * and the discriminant and publishes any discovered proper divisor. */
int ref_batch_begin_mapped(ref_batch *batch, const ref_plan *plan, mpz_srcptr n,
                           mpz_srcptr x, mpz_srcptr z, mpz_srcptr a24);
/* The source remains borrowed until the batch drains or is abandoned.
 * Calls execute synchronously on the batch owner. For resume, supply a
 * source bound to the first unsearched assignment. Its first index is zero. */
int ref_batch_begin_source(ref_batch *batch, const ref_plan *plan, mpz_srcptr n,
                           ref_curve_source source, void *opaque, size_t count);
/* Polynomial builds accept a translated chart with a Dickson degree-three
 * plan. The source has the same borrowing and resume rules as above. */
int ref_batch_begin_translated_source(ref_batch *batch, const ref_plan *plan,
    mpz_srcptr n, ref_translated_source source, void *opaque, size_t count);
ref_status ref_batch_step(ref_batch *batch, unsigned actions, unsigned millis,
                          ref_progress *progress);
void ref_batch_cancel(ref_batch *batch);
/* Discard a drained batch while retaining reusable allocation. */
void ref_batch_abandon(ref_batch *batch);
int ref_batch_factor(const ref_batch *batch, mpz_ptr out);
int ref_batch_stage_one(const ref_batch *batch, mpz_ptr x, mpz_ptr z,
                        mpz_ptr a24);
/* Polynomial builds export X, Z, alpha and beta at the stage-one boundary.
 * All four output integers must be distinct. */
int ref_batch_translated_stage_one(const ref_batch *batch, mpz_ptr x, mpz_ptr z,
                                   mpz_ptr alpha, mpz_ptr beta);

#endif
