/* Actual lazy Gray-table ownership, including injected realloc failure. */
#include "../qs/native/siqs/internal.h"
#include <stdlib.h>
#if !NQS_ACTIVE_GRAY_ROWS
#error "Gray row fixture requires the explicit active-row option"
#endif

static _Thread_local uint32_t fixture_fail_next, fixture_reallocations;

static void *fixture_reallocate(void *pointer, size_t bytes) {
    ++fixture_reallocations;
    if (fixture_fail_next) { fixture_fail_next = 0; return NULL; }
    return realloc(pointer, bytes);
}

#define NQS_GRAY_ROWS_REALLOC fixture_reallocate
#include "../qs/native/siqs/polynomial.c"

int nqs_fixture_gray_rows(const uint32_t *config, uint64_t *output,
                          size_t length) {
    if (!config || !output || length != 10 || !config[0] || config[0] > 60000
        || config[1] >= NQS_MAX_A || config[3] > 1) return 0;
    uint32_t count = config[0], first = config[1], requested = config[2];
    fixture_fail_next = fixture_reallocations = 0;
    nqs_poly poly;
    int ok = nqs_poly_init(&poly, count);
    if (!ok) { nqs_poly_clear(&poly); return 0; }
    if (poly.increments || poly.increment_rows) {
        nqs_poly_clear(&poly); return 0;
    }
    if (first && !reserve_gray_rows(&poly, count, first)) {
        nqs_poly_clear(&poly); return 0;
    }
    size_t elements = (size_t)first * count;
    for (size_t i = 0; i < elements; ++i)
        poly.increments[i] = (uint32_t)i ^ UINT32_C(0xa5a50000);
    uintptr_t original = (uintptr_t)poly.increments;
    uint32_t calls = fixture_reallocations;
    fixture_fail_next = config[3];
    int reserved = reserve_gray_rows(&poly, count, requested);
    uint64_t values[10] = {
        1, (uint64_t)reserved, first, poly.increment_rows, calls,
        fixture_reallocations, original == (uintptr_t)poly.increments,
        1, (uint64_t)poly.increment_rows * count * sizeof(uint32_t), 0};
    for (size_t i = 0; i < elements; ++i)
        if (poly.increments[i] != ((uint32_t)i ^ UINT32_C(0xa5a50000)))
            values[7] = 0;
    nqs_poly_clear(&poly);
    values[9] = 1;
    fixture_fail_next = 0;
    for (size_t i = 0; i < length; ++i) output[i] = values[i];
    return 1;
}

/* Four families share one actual polynomial owner. Snapshots let the Python
 * oracle check every sampled root; metadata distinguishes active from retained
 * capacity. Deliberate failure takes the production family error path. */
int nqs_fixture_gray_reuse(nqs_context *ctx, const uint32_t *config,
                           uint32_t *roots, uint64_t *metadata) {
    if (!ctx || ctx->started || !config || !roots || !metadata
        || !config[0] || config[0] > 16 || config[1] > 1) return 0;
    nqs_poly poly;
    int ok = nqs_poly_init(&poly, ctx->base.count);
    fixture_fail_next = config[1];
    fixture_reallocations = 0;
    for (uint32_t family = 0; ok && family < 4; ++family) {
        ok = nqs_poly_family(ctx, &poly, config[family + 2]);
        if (!ok) break;
        metadata[4 * family] = poly.factors;
        metadata[4 * family + 1] = poly.increment_rows;
        metadata[4 * family + 2] = fixture_reallocations;
        metadata[4 * family + 3] =
            (uint64_t)poly.increment_rows * ctx->base.count * sizeof(uint32_t);
        for (uint32_t gray = 0; ok && gray < config[0]; ++gray) {
            size_t offset = ((size_t)family * config[0] + gray)
                            * 2 * ctx->base.count;
            for (uint32_t i = 0; i < ctx->base.count; ++i) {
                roots[offset + 2 * i] = poly.root1[i];
                roots[offset + 2 * i + 1] = poly.root2[i];
            }
            if (gray + 1 < config[0]) ok = nqs_poly_next(ctx, &poly);
        }
    }
    nqs_poly_clear(&poly);
    fixture_fail_next = 0;
    return ok;
}
