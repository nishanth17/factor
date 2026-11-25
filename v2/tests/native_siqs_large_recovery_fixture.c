/* Private exact recovery fixture, never part of the production ABI. It uses
 * the actual sieve/header, a tiny queue, and stops only at observation sites. */
#include "../qs/native/siqs/internal.h"
#include <string.h>

#if !(NQS_LARGE_RECOVERY_QUEUE && NQS_NEON && !NQS_GROUP_HIT_FILTER)
#error "large recovery fixture requires the eligible native producer"
#endif

static _Thread_local uint64_t fixture_counts[12];
static _Thread_local uint32_t fixture_stop_group, fixture_stop_division;

static void fixture_group(nqs_worker *w, uint32_t group) {
    ++fixture_counts[6];
    if (group == fixture_stop_group)
        atomic_store_explicit(&w->ctx->stop, 1, memory_order_relaxed);
}

static void fixture_division(nqs_worker *w) {
    ++fixture_counts[7];
    if (fixture_stop_division && fixture_counts[7] == fixture_stop_division)
        atomic_store_explicit(&w->ctx->stop, 1, memory_order_relaxed);
}

static void fixture_record(uint32_t prime, uint32_t id) {
    ++fixture_counts[5];
    fixture_counts[10] = (fixture_counts[10] ^ (((uint64_t)prime << 32) | id))
                         * UINT64_C(1099511628211);
}

static void fixture_batch(uint32_t length) {
    if (!length) return;
    ++fixture_counts[8];
    if (length > fixture_counts[9]) fixture_counts[9] = length;
}

#define NQS_LARGE_QUEUE_CAPACITY 7U
#define NQS_LARGE_PRODUCER_HOOK(w) (++fixture_counts[2])
#define NQS_LARGE_QUERY_HOOK(w, at) (++fixture_counts[3])
#define NQS_LARGE_ENQUEUE_HOOK(prime, id) (++fixture_counts[4])
#define NQS_LARGE_GROUP_HOOK(w, group) fixture_group(w, group)
#define NQS_LARGE_DIVISION_HOOK(w) fixture_division(w)
#define NQS_LARGE_RECORD_HOOK(prime, id) fixture_record(prime, id)
#define NQS_LARGE_BATCH_HOOK(length) fixture_batch(length)
#include "../qs/native/siqs/sieve.c"

static int fixture_original_large(nqs_worker *w) {
    uint32_t previous = 0;
    /* This is the original eligible unfiltered/no-score group/hit traversal.
     * It calls the same report_index and divide functions as production. */
    for (uint32_t group = 0; group < w->direct_groups; ++group) {
        if (!(group & 63)) {
            fixture_group(w, group);
            if (atomic_load_explicit(&w->ctx->stop, memory_order_relaxed)) return 2;
        }
        uint32_t end = w->group_ends[group];
        uint32_t start = w->ctx->base.medium + 16 * group;
        for (uint32_t at = previous; at < end; ++at) {
            ++fixture_counts[3];
            uint32_t hit = w->hits[at];
            uint32_t id = report_index(w, hit & w->offset_mask);
            uint32_t prime = start + ((hit >> w->offset_bits) & 15);
            if (id == NQS_NONE) continue;
            fixture_record(prime, id);
            ++fixture_counts[4];
            if (!divide(w, w->candidates + id, prime)) return 0;
        }
        previous = end;
    }
    return 1;
}

int nqs_fixture_large_recovery(uint32_t mode, uint32_t bits,
    const uint32_t *primes, uint32_t prime_count,
    const uint32_t *offsets, uint32_t count,
    const uint32_t *hits, uint32_t hit_count,
    const uint32_t *ends, uint32_t groups,
    const char *norms, size_t norm_bytes, uint64_t kept,
    uint32_t stop_group, uint32_t stop_division,
    uint32_t *exponents, size_t exponent_count,
    char *remaining, size_t remaining_bytes, uint64_t *counts, size_t count_length) {
    const uint32_t medium = 4;
    if (mode > 1 || bits < 16 || bits > 18 || count > 64
        || !primes || prime_count < medium || prime_count > 60000
        || groups != (prime_count - medium + 15) / 16
        || (groups && !ends) || (hit_count && !hits)
        || !counts || count_length != 12 || (mode == 0 && stop_division)
        || norm_bytes != (size_t)128 * count
        || exponent_count != (size_t)prime_count * count
        || remaining_bytes != (size_t)128 * count
        || (count && (!offsets || !norms || !exponents || !remaining))) return 0;
    uint32_t width = 1U << bits, mask = width - 1;
    uint32_t allowed = mask | (15U << bits) | (255U << 24);
    uint32_t previous = 0;
    for (uint32_t group = 0; group < groups; ++group) {
        uint32_t end = ends[group];
        if (end < previous || end > hit_count
            || end - previous > (16U << (bits - 14))) return 0;
        for (uint32_t at = previous; at < end; ++at) {
            uint32_t prime = medium + 16 * group + ((hits[at] >> bits) & 15);
            if (prime >= prime_count || (hits[at] & ~allowed)) return 0;
        }
        previous = end;
    }
    if (previous != hit_count) return 0;
    for (uint32_t i = medium; i < prime_count; ++i)
        if (primes[i] < 32768 || primes[i] > 2000000
            || (i > medium && primes[i] <= primes[i - 1])) return 0;
    for (uint32_t id = 0; id < count; ++id)
        if (offsets[id] >= width || (id && offsets[id] <= offsets[id - 1])
            || !memchr(norms + 128 * id, 0, 128)) return 0;

    nqs_context ctx = {0};
    ctx.base.prime = (uint32_t *)primes;
    ctx.base.count = prime_count; ctx.base.medium = medium;
    ctx.config.blocks = 1U << (bits - 16);
    if (pthread_mutex_init(&ctx.mutex, NULL)) return 0;
    nqs_worker worker = {0};
    worker.ctx = &ctx;
    worker.global_hits = worker.sparse = 1;
    worker.offset_bits = bits; worker.offset_mask = mask;
    worker.interval_width = width; worker.direct_groups = groups;
    worker.hits = (nqs_hit *)hits; worker.group_ends = (uint32_t *)ends;
    worker.candidate_count = count;
    worker.report_bits = calloc(width / 64, sizeof(uint64_t));
    worker.candidates = calloc(count ? count : 1, sizeof(nqs_candidate));
    uint32_t initialized = 0;
    int result = 0;
    if (!worker.report_bits || !worker.candidates) goto finished;
    for (uint32_t id = 0; id < count; ++id) {
        nqs_candidate *candidate = worker.candidates + id;
        mpz_init2(candidate->remaining, 384); ++initialized;
        if (mpz_set_str(candidate->remaining, norms + 128 * id, 10)
            || mpz_sgn(candidate->remaining) <= 0
            || mpz_sizeinbase(candidate->remaining, 2) > 384) goto finished;
        candidate->offset = offsets[id];
        if ((kept >> id) & 1)
            worker.report_bits[offsets[id] >> 6] |= UINT64_C(1) << (offsets[id] & 63);
    }
    memset(fixture_counts, 0, sizeof(fixture_counts));
    fixture_counts[0] = 1; fixture_counts[1] = mode;
    fixture_counts[10] = UINT64_C(14695981039346656037);
    fixture_stop_group = stop_group;
    fixture_stop_division = stop_division;
    result = mode ? recover_large_batched(&worker) : fixture_original_large(&worker);
    fixture_counts[11] = atomic_load_explicit(&ctx.stop, memory_order_relaxed);
    memcpy(counts, fixture_counts, sizeof(fixture_counts));
    if (result == 1) {
        /* Partial private valuations are deliberately invisible on a stop.
         * Only complete recovery commits either public output buffer. */
        for (uint32_t id = 0; id < count; ++id) {
            nqs_candidate *candidate = worker.candidates + id;
            memset(exponents + (size_t)id * prime_count, 0,
                   (size_t)prime_count * sizeof(uint32_t));
            for (uint32_t j = 0; j < candidate->count; ++j)
                exponents[(size_t)id * prime_count + candidate->factors[j].index]
                    = candidate->factors[j].exponent;
            mpz_get_str(remaining + 128 * id, 10, candidate->remaining);
        }
    }
finished:
    fixture_stop_group = UINT32_MAX; fixture_stop_division = 0;
    for (uint32_t id = 0; id < initialized; ++id)
        mpz_clear(worker.candidates[id].remaining);
    free(worker.candidates); free(worker.report_bits);
    pthread_mutex_destroy(&ctx.mutex);
    return result;
}
