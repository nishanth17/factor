#include "curve.h"

#include <stdlib.h>
#include <string.h>
#include <time.h>

ref_batch *ref_batch_create_capacity(size_t capacity)
{
    if (!capacity || capacity > REF_MAX_CURVES) {
        return NULL;
    }
    ref_batch *batch = calloc(1, sizeof(*batch) + capacity * sizeof(uint64_t));
    if (batch) {
        batch->sigma_capacity = capacity;
        mpz_init(batch->n);
        mpz_init(batch->factor);
        for (unsigned i = 0; i < sizeof(batch->scratch) / sizeof(*batch->scratch); ++i) {
            mpz_init(batch->scratch[i]);
        }
        atomic_init(&batch->cancelled, false);
        batch->status = REF_ECM_ERROR;
    }
    return batch;
}

ref_batch *ref_batch_create(void)
{
    return ref_batch_create_capacity(REF_MAX_CURVES);
}

int ref_batch_reserve_babies(ref_batch *batch, const ref_plan *plan)
{
    size_t count = plan->paired_wheel / 2 + 1;
    if (!plan->two_count || count <= sizeof(batch->small_baby) / sizeof(ref_point)) {
        batch->baby = batch->small_baby;
        return 0;
    }
    if (count > batch->baby_capacity) {
        ref_point *points = realloc(batch->expanded_baby, count * sizeof(*points));
        if (!points) {
            return -1;
        }
        batch->expanded_baby = points;
        batch->baby_capacity = count;
    }
    batch->baby = batch->expanded_baby;
    return 0;
}

void ref_batch_destroy(ref_batch *batch)
{
    if (batch) {
#ifdef REF_WITH_POLYNOMIAL
        ref_wide_release(batch);
#endif
        mpz_clear(batch->n);
        mpz_clear(batch->factor);
        for (unsigned i = 0; i < sizeof(batch->scratch) / sizeof(*batch->scratch); ++i) {
            mpz_clear(batch->scratch[i]);
        }
        free(batch->expanded_baby);
        free(batch);
    }
}

int ref_batch_set_poll(ref_batch *batch, ref_poll poll, void *opaque)
{
    if (!batch || batch->status == REF_ECM_MORE) {
        return -1;
    }
    batch->poll = poll;
    batch->poll_data = opaque;
    return 0;
}

#ifndef REF_WITH_POLYNOMIAL
uint64_t ref_batch_wide_work(const ref_batch *batch)
{
    (void)batch;
    return 0;
}
#endif

/* A batch borrows an immutable plan and owns the modulus-specific
 * scratch. Curve boundaries are the durable unit of progress. */
static int bind_batch(ref_batch *batch, const ref_plan *plan, mpz_srcptr n,
                size_t count)
{
    if (plan->wheel && mpz_sizeinbase(n, 2) > 8 * REF_WIDE_INTEGER_BYTES) {
        return -1;
    }
    if (ref_batch_reserve_babies(batch, plan) || !ref_point_modulus_init(&batch->mod, n)) {
        return -1;
    }

#ifdef REF_WITH_POLYNOMIAL
    if (batch->wide && (!plan->wheel || plan->codec != batch->wide_codec ||
                        mpz_cmp(batch->n, n) != 0 || !ref_wide_matches(batch, plan))) {
        ref_wide_release(batch);
    }
#endif
    mpz_set(batch->n, n);
    batch->curve_count = count;
    batch->plan = plan;
    batch->progress = (ref_progress){0};
    batch->status = REF_ECM_MORE;
    batch->phase = REF_SETUP;
    batch->two_ready = false;
    batch->source = NULL;
    batch->source_data = NULL;
    batch->source_offset = 0;
#ifdef REF_WITH_POLYNOMIAL
    batch->translated_source = NULL;
#endif
    atomic_store(&batch->cancelled, false);
    return 0;
}

int ref_batch_begin(ref_batch *batch, const ref_plan *plan, mpz_srcptr n,
                    const uint64_t *sigmas, size_t count)
{
    if (!batch || batch->status == REF_ECM_MORE || !plan || !n || !sigmas ||
        count == 0 || count > batch->sigma_capacity) {
        return -1;
    }
    for (size_t i = 0; i < count; ++i) {
        if (!ref_sigma_valid(plan, sigmas[i])) {
            return -1;
        }
    }
    if (bind_batch(batch, plan, n, count)) {
        return -1;
    }
    memcpy(batch->sigmas, sigmas, count * sizeof(*sigmas));
    return 0;
}

bool ref_mapped_valid(mpz_srcptr n, mpz_srcptr x, mpz_srcptr z, mpz_srcptr a24)
{
    return mpz_sgn(x) >= 0 && mpz_sgn(z) >= 0 && mpz_sgn(a24) >= 0 &&
           mpz_cmp(x, n) < 0 && mpz_cmp(z, n) < 0 && mpz_cmp(a24, n) < 0 &&
           (mpz_sgn(x) || mpz_sgn(z));
}

bool ref_mapped_encode(ref_batch *batch, mpz_srcptr x, mpz_srcptr z, mpz_srcptr a24)
{
    return ref_encode(&batch->point.x, x, &batch->mod) &&
           ref_encode(&batch->point.z, z, &batch->mod) &&
           ref_encode(&batch->a24.encoded, a24, &batch->mod);
}

int ref_batch_begin_mapped(ref_batch *batch, const ref_plan *plan, mpz_srcptr n,
                           mpz_srcptr x, mpz_srcptr z, mpz_srcptr a24)
{
    if (!batch || batch->status == REF_ECM_MORE || !plan ||
        plan->family != REF_SUYAMA || !n || !x || !z || !a24 ||
        !ref_mapped_valid(n, x, z, a24)) {
        return -1;
    }
    if (bind_batch(batch, plan, n, 1)) {
        return -1;
    }
    if (!ref_mapped_encode(batch, x, z, a24)) {
        ref_batch_abandon(batch);
        return -1;
    }
    batch->phase = REF_SETUP_MAPPED;
    return 0;
}

int ref_batch_begin_source(ref_batch *batch, const ref_plan *plan, mpz_srcptr n,
                           ref_curve_source source, void *opaque, size_t count)
{
    if (!batch || batch->status == REF_ECM_MORE || !plan ||
        plan->family != REF_SUYAMA || !n || !source ||
        !count || count > batch->sigma_capacity ||
        bind_batch(batch, plan, n, count)) {
        return -1;
    }
    batch->source = source;
    batch->source_data = opaque;
    batch->phase = REF_SETUP_SOURCE;
    return 0;
}

#ifdef REF_WITH_POLYNOMIAL
int ref_batch_begin_translated_source(ref_batch *batch, const ref_plan *plan,
    mpz_srcptr n, ref_translated_source source, void *opaque, size_t count)
{
    if (!batch || batch->status == REF_ECM_MORE || !plan || !plan->dickson3 ||
        plan->family != REF_SUYAMA || !n || !source ||
        !count || count > batch->sigma_capacity || bind_batch(batch, plan, n, count)) {
        return -1;
    }
    batch->translated_source = source;
    batch->source_data = opaque;
    batch->phase = REF_SETUP_SOURCE;
    return 0;
}
#endif

void ref_batch_cancel(ref_batch *batch)
{
    if (batch) {
        atomic_store(&batch->cancelled, true);
    }
}

void ref_batch_abandon(ref_batch *batch)
{
    if (batch) {
        batch->status = REF_ECM_ERROR;
        batch->two_ready = false;
        batch->plan = NULL;
        batch->source = NULL;
        batch->source_data = NULL;
#ifdef REF_WITH_POLYNOMIAL
        batch->translated_source = NULL;
#endif
    }
}

static uint64_t clock_ns(void)
{
    struct timespec now;
    if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) {
        return 0;
    }
    return 1000000000ull * (uint64_t)now.tv_sec + (uint64_t)now.tv_nsec;
}

static inline __attribute__((always_inline))
ref_status step_batch(ref_batch *batch, unsigned actions, unsigned millis,
                      ref_progress *progress, bool prac_grant)
{
    if (!batch || !progress || !actions || !millis || millis > 10) {
        return REF_ECM_ERROR;
    }
    uint64_t start = clock_ns();
    if (!start) {
        return REF_ECM_ERROR;
    }

    uint64_t deadline = start + 1000000ull * millis;
    for (unsigned i = 0; i < actions && batch->status == REF_ECM_MORE; ++i) {
        if (atomic_load(&batch->cancelled)) {
            batch->status = REF_ECM_CANCELLED;
            break;
        }
        bool deadline_check = i % 16 == 0 || batch->phase == REF_TWO_POLYNOMIAL ||
                              batch->phase == REF_SETUP_SOURCE;
        if (prac_grant) {
            /* Finish the reserved PRAC actions while the coordinator polls.
             * Check the clock before starting polynomial preparation. */
            deadline_check = batch->phase != REF_ONE &&
                (deadline_check || batch->phase == REF_TWO_SETUP);
        }
        if (deadline_check) {
            uint64_t now = clock_ns();
            if (!now) {
                batch->status = REF_ECM_ERROR;
                break;
            }
            if (now >= deadline) {
                break;
            }
        }
        ++batch->progress.actions;
        ref_curve_action(batch);
    }

    *progress = batch->progress;
    return batch->status;
}

ref_status ref_batch_step(ref_batch *batch, unsigned actions, unsigned millis,
                          ref_progress *progress)
{
    return step_batch(batch, actions, millis, progress, false);
}

ref_status ref_batch_step_prac_grant(ref_batch *batch, unsigned actions,
                                     unsigned millis, ref_progress *progress)
{
    return step_batch(batch, actions, millis, progress, true);
}

int ref_batch_factor(const ref_batch *batch, mpz_ptr out)
{
    if (!batch || !out || batch->status != REF_ECM_FACTOR) {
        return -1;
    }
    mpz_set(out, batch->factor);
    return 0;
}

int ref_batch_stage_one(const ref_batch *batch, mpz_ptr x, mpz_ptr z,
                        mpz_ptr a24)
{
    if (!batch || !x || !z || !a24 || x == z || x == a24 || z == a24 ||
        !batch->two_ready) {
        return -1;
    }
#ifdef REF_WITH_POLYNOMIAL
    if (batch->translated_source) {
        return -1;
    }
#endif
    ref_decode(x, &batch->point.x, &batch->mod);
    ref_decode(z, &batch->point.z, &batch->mod);
    ref_decode(a24, &batch->a24.encoded, &batch->mod);
    return 0;
}

#ifdef REF_WITH_POLYNOMIAL
int ref_batch_translated_stage_one(const ref_batch *batch, mpz_ptr x, mpz_ptr z,
                                   mpz_ptr alpha, mpz_ptr beta)
{
    if (!batch || !batch->translated_source || !batch->two_ready ||
        !x || !z || !alpha || !beta || x == z || x == alpha ||
        x == beta || z == alpha || z == beta || alpha == beta) {
        return -1;
    }
    ref_decode(x, &batch->point.x, &batch->mod);
    ref_decode(z, &batch->point.z, &batch->mod);
    ref_decode(alpha, &batch->translated.alpha, &batch->mod);
    ref_decode(beta, &batch->translated.beta, &batch->mod);
    return 0;
}
#endif
