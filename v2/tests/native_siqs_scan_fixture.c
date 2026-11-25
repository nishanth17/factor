/* Independent admission of the actual wide sparse scanner and poll sites. */
#include "../qs/native/siqs/internal.h"
#if !NQS_WIDE_SPARSE_SCAN || !NQS_NEON
#error "Sparse scan fixture requires the explicit wide NEON scan option"
#endif

static _Thread_local uint32_t fixture_stop_at, fixture_stop_kind;
static _Thread_local uint32_t fixture_polls, fixture_last, fixture_bad;

static int fixture_scan_stopped(nqs_context *ctx, uint32_t offset) {
    if ((!fixture_polls && offset) || (offset & 255)
        || (fixture_polls && offset != fixture_last + 256)) fixture_bad = 1;
    ++fixture_polls;
    fixture_last = offset;
    if (offset == fixture_stop_at) {
        if (fixture_stop_kind)
            atomic_store_explicit(&ctx->collection_done, 1, memory_order_relaxed);
        else atomic_store_explicit(&ctx->stop, 1, memory_order_relaxed);
    }
    return atomic_load_explicit(&ctx->stop, memory_order_relaxed)
           || atomic_load_explicit(&ctx->collection_done, memory_order_relaxed);
}

#define NQS_SPARSE_SCAN_STOPPED(ctx, offset) fixture_scan_stopped(ctx, offset)
#include "../qs/native/siqs/sieve.c"

int nqs_fixture_sparse_scan(const uint8_t *scores, size_t length,
                            const uint32_t *config, uint32_t *offsets,
                            size_t capacity, uint32_t *metadata, size_t count) {
    if (!scores || !config || !offsets || !metadata || capacity != 64 || count != 5
        || length < 128 || length > 16 * NQS_BLOCK || (length & 127)
        || config[1] > 1 || config[2] > 1 || config[3] > 1
        || (config[0] != NQS_NONE && (config[0] >= length || (config[0] & 255)))
        || ranges_overlap(scores, length, offsets, capacity * sizeof(*offsets))
        || ranges_overlap(scores, length, metadata, count * sizeof(*metadata))
        || ranges_overlap(offsets, capacity * sizeof(*offsets), metadata,
                           count * sizeof(*metadata))) return -3;
    nqs_context ctx = {0};
    nqs_worker worker = {0};
    atomic_store_explicit(&ctx.stop, config[2], memory_order_relaxed);
    atomic_store_explicit(&ctx.collection_done, config[3], memory_order_relaxed);
    worker.ctx = &ctx;
    worker.interval = (uint8_t *)scores;
    worker.interval_width = (uint32_t)length;
    fixture_stop_at = config[0]; fixture_stop_kind = config[1];
    fixture_polls = fixture_last = fixture_bad = 0;
    int result = collect_sparse_offsets(&worker);
    if (result >= 0)
        for (uint32_t i = 0; i < (uint32_t)result; ++i)
            offsets[i] = worker.sparse_offsets[i];
    metadata[0] = fixture_polls; metadata[1] = fixture_last;
    metadata[2] = fixture_bad;
    metadata[3] = atomic_load_explicit(&ctx.stop, memory_order_relaxed);
    metadata[4] = atomic_load_explicit(&ctx.collection_done, memory_order_relaxed);
    return result;
}
