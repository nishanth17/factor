/* Private admission translation unit, never part of the production build.
 * It includes the exact sieve source and injects stops only at the new
 * division-phase observation sites. No production ABI entry is added. */
#include "../qs/native/siqs/internal.h"
#include <string.h>

static _Thread_local uint32_t fixture_division_polls, fixture_stop_poll;
static _Thread_local uint32_t fixture_batches, fixture_max_batch;
static _Thread_local uint64_t fixture_order;

static void fixture_division_hook(nqs_worker *worker) {
    ++fixture_division_polls;
    if (fixture_stop_poll && fixture_division_polls == fixture_stop_poll)
        atomic_store_explicit(&worker->ctx->stop, 1, memory_order_relaxed);
}

static void fixture_batch_hook(uint32_t length) {
    if (!length) return;
    ++fixture_batches;
    if (length > fixture_max_batch) fixture_max_batch = length;
}

static void fixture_record_hook(uint32_t group, uint32_t report, uint32_t mask) {
    for (uint32_t lane = 0; lane < 4; ++lane)
        if (mask & (1U << lane))
            fixture_order = (fixture_order ^ (((uint64_t)(group + lane) << 32)
                                               | report)) * UINT64_C(1099511628211);
}

/* Seven records force repeated full/drain/resume within a sparse polynomial. */
#define NQS_RESIEVE_QUEUE_CAPACITY 7U
#define NQS_BATCHED_RESIEVE_DIVISION_HOOK(worker) fixture_division_hook(worker)
#define NQS_BATCHED_RESIEVE_BATCH_HOOK(worker, length) fixture_batch_hook(length)
#define NQS_BATCHED_RESIEVE_RECORD_HOOK(group, report, mask) \
    fixture_record_hook(group, report, mask)
#include "../qs/native/siqs/sieve.c"

int nqs_fixture_resieve(const uint32_t *offsets, const char *norms,
                         uint32_t count, uint32_t prime_count, const uint32_t *first,
                         const uint32_t *second, const uint32_t *shifts,
                         uint64_t kept, uint32_t query_stop,
                         uint32_t division_stop, uint32_t *exponents,
                         char *remaining, uint64_t *counts) {
    if (count > NQS_SPARSE_REPORTS || !prime_count || prime_count > 12
        || !first || !second || !shifts || !counts
        || (count && (!offsets || !norms || !exponents || !remaining))) return 0;
    uint32_t primes[12] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41};
    uint32_t reciprocal[12], inverses[12];
    for (uint32_t lane = 0; lane < prime_count; ++lane) {
        uint32_t p = primes[lane];
        if (shifts[lane] >= p || (first[lane] >= p && first[lane] != NQS_NONE)
            || (second[lane] >= p && second[lane] != NQS_NONE)) return 0;
        reciprocal[lane] = (uint32_t)(((UINT64_C(1) << 32) + p - 1) / p);
        inverses[lane] = nqs_odd_inverse32(p);
    }
    nqs_context ctx = {0};
    ctx.base.prime = primes; ctx.base.reciprocal = reciprocal;
    ctx.base.small_inverse = inverses; ctx.base.block_shift = (uint32_t *)shifts;
    ctx.base.count = ctx.base.medium = prime_count;
    ctx.debug_audit_recovery = 1; ctx.debug_stop_resieve = query_stop;
    nqs_worker worker = {0};
    worker.ctx = &ctx; worker.candidate_count = count;
    worker.poly.root1 = (uint32_t *)first; worker.poly.root2 = (uint32_t *)second;
    worker.valid_reports = kept; worker.offset_bits = 18;
    worker.global_hits = worker.sparse = 1;
    worker.candidates = calloc(count ? count : 1, sizeof(nqs_candidate));
    if (!worker.candidates) return 0;
    uint32_t initialized = 0;
    int result = 0;
    for (uint32_t index = 0; index < count; ++index) {
        nqs_candidate *candidate = worker.candidates + index;
        if (offsets[index] >= 524288 || !memchr(norms + 128 * index, 0, 128))
            goto finished;
        mpz_init(candidate->remaining); ++initialized;
        if (mpz_set_str(candidate->remaining, norms + 128 * index, 10)
            || mpz_sgn(candidate->remaining) <= 0
            || mpz_sizeinbase(candidate->remaining, 2) > 384) goto finished;
        candidate->offset = offsets[index];
    }
    fixture_division_polls = 0; fixture_stop_poll = division_stop;
    fixture_batches = fixture_max_batch = 0;
    fixture_order = UINT64_C(14695981039346656037);
    result = recover_reports(&worker, 0);
    counts[0] = worker.resieve_vectors; counts[1] = worker.resieve_scalar;
    counts[2] = fixture_division_polls;
    counts[3] = NQS_SMALL_CREDIT
        ? (uint64_t)__builtin_popcountll(kept & (count == 64 ? UINT64_MAX
                                      : (UINT64_C(1) << count) - 1)) : count;
    counts[4] = NQS_BATCHED_RESIEVE && NQS_NEON;
    counts[5] = NQS_SMALL_CREDIT != 0;
    counts[6] = fixture_batches; counts[7] = fixture_max_batch;
    counts[8] = fixture_order;
    if (result == 1) {
        /* Inputs and result buffers are private and disjoint in admission.
         * Interrupted recovery leaves every public result byte untouched. */
        for (uint32_t index = 0; index < count; ++index) {
            nqs_candidate *candidate = worker.candidates + index;
            for (uint32_t lane = 0; lane < prime_count; ++lane)
                exponents[prime_count*index+lane] = 0;
            for (uint32_t j = 0; j < candidate->count; ++j)
                exponents[prime_count*index+candidate->factors[j].index] = candidate->factors[j].exponent;
            mpz_get_str(remaining + 128*index, 10, candidate->remaining);
        }
    }
finished:
    fixture_stop_poll = 0;
    for (uint32_t index = 0; index < initialized; ++index)
        mpz_clear(worker.candidates[index].remaining);
    free(worker.candidates);
    return result;
}
