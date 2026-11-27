#ifndef FACTOR_NATIVE_SIQS_LARGE_RECOVERY_H
#define FACTOR_NATIVE_SIQS_LARGE_RECOVERY_H
/* Only registered global sparse streams without filters or mutable score
 * exits enter. The caller proves <=64 reports and compressed hit geometry. */
#if NQS_LARGE_RECOVERY_TRACE
#include <stdio.h>
static _Thread_local uint32_t large_recovery_traced;
#endif
#ifndef NQS_LARGE_QUEUE_CAPACITY
#define NQS_LARGE_QUEUE_CAPACITY 64U
#endif
_Static_assert(NQS_LARGE_QUEUE_CAPACITY > 0 && NQS_LARGE_QUEUE_CAPACITY <= 64,
               "large-hit positive queue holds one to64 records");

typedef struct {
    uint32_t group, hit;
} nqs_large_cursor;

/* Intersect the sparse hit stream with the candidate bitmap. The
 * bounded queue stages positive matches before GMP division. */
static __attribute__((noinline)) int queue_large_hits(
    nqs_worker *w, nqs_large_cursor *restrict cursor,
    uint32_t *restrict pending, uint32_t *restrict length) {
#ifdef NQS_LARGE_PRODUCER_HOOK
    NQS_LARGE_PRODUCER_HOOK(w);
#endif
    nqs_context *ctx = w->ctx;
    const nqs_hit *hits = w->hits;
    const uint32_t *ends = w->group_ends;
    const uint64_t *bitmap = w->report_bits;
    const nqs_candidate *candidates = w->candidates;
    uint32_t groups = w->direct_groups, medium = ctx->base.medium;
    uint32_t bits = w->offset_bits, mask = w->offset_mask;
    uint32_t reports = w->candidate_count;
    uint32_t group = cursor->group, at = cursor->hit, used = 0;
    for (; group < groups; ++group) {
        uint32_t begin = group ? ends[group - 1] : 0;
        uint32_t end = ends[group];
        /* A full queue may return in the middle of a group. Observe the
         * original g&63 site only when entering that group, including empty
         * groups. Resume always names the first unqueried hit. */
        if (at == begin && !(group & 63)) {
#ifdef NQS_LARGE_GROUP_HOOK
            NQS_LARGE_GROUP_HOOK(w, group);
#endif
            if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 2;
        }
        uint32_t start = medium + 16 * group;
        for (; at < end; ++at) {
#if NQS_LARGE_RECOVERY_TRACE
            if (!(large_recovery_traced & 1)) {
                large_recovery_traced |= 1;
                fprintf(stderr, "NQS_LARGE_RECOVERY queries\n");
            }
#endif
#ifdef NQS_LARGE_QUERY_HOOK
            NQS_LARGE_QUERY_HOOK(w, at);
#endif
            uint32_t hit = hits[at], offset = hit & mask;
            if (!((bitmap[offset >> 6] >> (offset & 63)) & 1)) continue;
            /* Sparse construction keeps offsets ordered and immutable. GMP
             * consumption changes only remaining values and factor records.
             * This specialized lookup has no dense/global geometry branch. */
            uint32_t low = 0, high = reports;
            while (low < high) {
                uint32_t middle = low + (high - low) / 2;
                if (candidates[middle].offset < offset) low = middle + 1;
                else high = middle;
            }
            if (low == reports || candidates[low].offset != offset) continue;
            uint32_t prime = start + ((hit >> bits) & 15);
            /* The registered base has <=60000 primes; low<64. Fields are
             * disjoint and the complete record is below2^22 in u32. */
            pending[used++] = (prime << 6) | low;
#ifdef NQS_LARGE_ENQUEUE_HOOK
            NQS_LARGE_ENQUEUE_HOOK(prime, low);
#endif
            if (used == NQS_LARGE_QUEUE_CAPACITY) {
                ++at;
                if (at == end) ++group;
                goto filled;
            }
        }
    }
filled:
    cursor->group = group;
    cursor->hit = at;
    *length = used;
    return 1;
}

static int recover_large_batched(nqs_worker *w) {
    nqs_large_cursor cursor = {0, 0};
    uint32_t pending[NQS_LARGE_QUEUE_CAPACITY], consumed = 0;
    while (cursor.group < w->direct_groups) {
        uint32_t length = 0;
        int status = queue_large_hits(w, &cursor, pending, &length);
        if (status != 1) return status;
#ifdef NQS_LARGE_BATCH_HOOK
        NQS_LARGE_BATCH_HOOK(length);
#endif
        for (uint32_t record = 0; record < length; ++record) {
            if (!(consumed++ & 15)) {
#ifdef NQS_LARGE_DIVISION_HOOK
                NQS_LARGE_DIVISION_HOOK(w);
#endif
                /* The queries and positive valuations have separate bounded
                 * cooperative observation units. No relation is published
                 * until the entire original recovery has completed. */
                if (atomic_load_explicit(&w->ctx->stop, memory_order_relaxed)
                    || atomic_load_explicit(&w->ctx->collection_done,
                                            memory_order_relaxed)) return 2;
            }
            uint32_t hit = pending[record], prime = hit >> 6, id = hit & 63;
#if NQS_LARGE_RECOVERY_TRACE
            if (!(large_recovery_traced & 2)) {
                large_recovery_traced |= 2;
                fprintf(stderr, "NQS_LARGE_RECOVERY divisions\n");
            }
#endif
#ifdef NQS_LARGE_RECORD_HOOK
            NQS_LARGE_RECORD_HOOK(prime, id);
#endif
            if (!divide(w, w->candidates + id, prime)) return 0;
        }
    }
    return 1;
}

#endif
