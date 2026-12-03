#include "internal.h"
#include <stdlib.h>
#include <string.h>
#ifndef NQS_MATRIX_FUSE2
#define NQS_MATRIX_FUSE2 0
#endif
#if NQS_NEON
#include <arm_neon.h>
#endif

typedef struct {
    nqs_context *ctx;
    uint64_t *rows, *masks, xors, limit;
    uint32_t count, columns, rw, mw;
    uint32_t *lengths, *pivots;
    int allocations;
} cached_matrix;

static int geometry(uint32_t count, uint32_t columns) {
    if (!count || !columns || count > 65536 || columns > 65536) return 0;
    uint64_t words = (uint64_t)count * ((columns + 63) / 64 + (count + 63) / 64);
    uint64_t metadata = (uint64_t)(count + columns) * sizeof(uint32_t);
    return words * sizeof(uint64_t) + metadata <= (UINT64_C(1) << 30);
}

static int stopped(const cached_matrix *s) {
    return s->ctx && atomic_load_explicit(&s->ctx->stop, memory_order_relaxed);
}

static void *metadata(cached_matrix *s, size_t bytes) {
    if (!s->allocations) return NULL;
    if (s->allocations > 0) --s->allocations;
    return malloc(bytes);
}

/* The dense GF(2) solver records pivots by their highest set bit.
 * XOR eliminates that bit, and the associated row masks retain
 * provenance for any resulting dependency. */
static uint32_t bit_length(const uint64_t *row, uint32_t words) {
    while (words && !row[words - 1]) --words;
    return words ? 64 * words - (uint32_t)__builtin_clzll(row[words - 1]) : 0;
}

static void xor_words(uint64_t *row, const uint64_t *pivot, uint32_t words) {
    uint32_t j = 0;
#if NQS_NEON
    for (; j + 1 < words; j += 2)
        vst1q_u64(row + j, veorq_u64(vld1q_u64(row + j), vld1q_u64(pivot + j)));
#endif
    for (; j < words; ++j) row[j] ^= pivot[j];
}


#if NQS_MATRIX_FUSE2
static inline __attribute__((always_inline)) void xor_two_pivots(
    uint64_t *row, const uint64_t *first, const uint64_t *second,
    uint32_t words) {
    uint32_t j = 0;
#if NQS_NEON
    for (; j + 1 < words; j += 2)
        vst1q_u64(row + j, veorq_u64(vld1q_u64(row + j),
            veorq_u64(vld1q_u64(first + j), vld1q_u64(second + j))));
#endif
    for (; j < words; ++j) row[j] ^= first[j] ^ second[j];
}
#endif

/* 0 refuses a contract/allocation, 1 finds a checked factor, 2 stops, 3 ends. */
static int eliminate(cached_matrix *s) {
    int result = 0;
    s->lengths = metadata(s, (size_t)s->count * sizeof(uint32_t));
    s->pivots = metadata(s, (size_t)s->columns * sizeof(uint32_t));
    if (!s->lengths || !s->pivots) goto done;
    memset(s->pivots, 255, (size_t)s->columns * sizeof(uint32_t));
    for (uint32_t i = 0; i < s->count; ++i) {
        if (stopped(s)) { result = 2; goto done; }
        s->lengths[i] = bit_length(s->rows + (size_t)i * s->rw, s->rw);
        if (s->lengths[i] > s->columns) goto done;
    }
    for (uint32_t i = 0; i < s->count; ++i) {
        if (stopped(s)) { result = 2; goto done; }
        uint64_t *mask = s->masks + (size_t)i * s->mw;
        memset(mask, 0, (size_t)s->mw * sizeof(uint64_t));
        mask[i / 64] = UINT64_C(1) << (i % 64);
    }
    for (uint32_t i = 0; i < s->count; ++i) {
        uint64_t *row = s->rows + (size_t)i * s->rw;
        uint64_t *mask = s->masks + (size_t)i * s->mw;
        for (;;) {
            if (stopped(s) || s->xors == s->limit) { result = 2; goto done; }
            uint32_t length = s->lengths[i];
            if (!length) {
                if (s->ctx && nqs_extract(s->ctx, mask, s->mw)) {
                    result = 1;
                    goto done;
                }
                break;
            }
            uint32_t bit = length - 1, previous = s->pivots[bit];
            if (previous == NQS_NONE) {
                s->pivots[bit] = i;
                break;
            }
            if (previous >= i || s->lengths[previous] != length) goto done;
            uint32_t width = (length + 63) / 64;
#if NQS_MATRIX_FUSE2
            if (s->limit - s->xors >= 2) {
                const uint64_t *first = s->rows + (size_t)previous * s->rw;
                uint64_t top = row[width - 1] ^ first[width - 1];
                /* A nonzero top word gives the exact next highest pivot
                 * without writing the intermediate row or scanning its
                 * lower words. A word crossing retains the original path. */
                if (top) {
                    uint32_t next_length = 64 * width
                        - (uint32_t)__builtin_clzll(top);
                    if (next_length >= length) goto done;
                    uint32_t second_index = s->pivots[next_length - 1];
                    if (second_index != NQS_NONE) {
                        if (second_index >= i
                            || s->lengths[second_index] != next_length) goto done;
                        if (stopped(s)) { result = 2; goto done; }
                        xor_two_pivots(row, first,
                            s->rows + (size_t)second_index * s->rw, width);
                        uint32_t first_words = (previous + 64) / 64;
                        uint32_t second_words = (second_index + 64) / 64;
                        uint32_t common = first_words < second_words
                                          ? first_words : second_words;
                        const uint64_t *first_mask = s->masks
                            + (size_t)previous * s->mw;
                        const uint64_t *second_mask = s->masks
                            + (size_t)second_index * s->mw;
                        /* Each mask is zero above its own immutable pivot
                         * index. Combine the shared prefix once, then apply
                         * only the longer tail, avoiding padded zero reads. */
                        xor_two_pivots(mask, first_mask, second_mask, common);
                        if (first_words > common)
                            xor_words(mask + common, first_mask + common,
                                      first_words - common);
                        else if (second_words > common)
                            xor_words(mask + common, second_mask + common,
                                      second_words - common);
                        s->xors += 2;
                        s->lengths[i] = bit_length(row, width);
                        if (s->lengths[i] >= next_length) goto done;
                        continue;
                    }
                }
            }
#endif
            xor_words(row, s->rows + (size_t)previous * s->rw, width);
            /* Earlier pivot masks contain only indices<=previous<i. The
             * current identity bit i cannot cancel, so its length is always
             * i+1. Only the previous mask's prefix can change this mask. */
            xor_words(mask, s->masks + (size_t)previous * s->mw, (previous + 64) / 64);
            ++s->xors;
            s->lengths[i] = bit_length(row, width);
            if (s->lengths[i] >= length) goto done;
        }
    }
    result = stopped(s) ? 2 : 3;
done:
    free(s->lengths); free(s->pivots);
    return result;
}

int nqs_cached_matrix_eligible(const nqs_context *ctx) {
    return ctx && geometry(ctx->row_count, ctx->base.count + 1);
}

int nqs_postprocess_cached(nqs_context *ctx) {
    if (!nqs_cached_matrix_eligible(ctx)) return 0;
    cached_matrix s = {.ctx = ctx, .count = ctx->row_count,
                       .columns = ctx->base.count + 1, .limit = UINT64_MAX,
                       .allocations = -1};
    s.rw = (s.columns + 63) / 64; s.mw = (s.count + 63) / 64;
    s.rows = calloc((size_t)s.count * s.rw, sizeof(uint64_t));
    s.masks = calloc((size_t)s.count * s.mw, sizeof(uint64_t));
    int result = 0, code = 0;
    if (!s.rows || !s.masks) goto done;
    ++ctx->matrix_cached_runs;
    for (uint32_t i = 0; i < s.count; ++i) {
        if (stopped(&s)) goto done;
        const nqs_row *row = ctx->rows + i;
        uint64_t *bits = s.rows + (size_t)i * s.rw;
        bits[0] = row->sign;
        for (uint32_t j = 0; j < row->count; ++j) {
            uint32_t bit = row->factors[j].index + 1;
            if (bit >= s.columns) goto done;
            if (row->factors[j].exponent & 1)
                bits[bit / 64] ^= UINT64_C(1) << (bit % 64);
        }
    }
    code = eliminate(&s);
    ctx->matrix_cached_xors += s.xors;
    result = code == 1;
done:
    free(s.rows); free(s.masks);
    if (!code && !stopped(&s)) nqs_fail(ctx, "cached native matrix allocation or invariant failed");
    return result;
}

static int disjoint(const void *a, size_t a_bytes, const void *b, size_t b_bytes) {
    uintptr_t x = (uintptr_t)a, y = (uintptr_t)b;
    return a && b && !(x % 8) && !(y % 8)
           && a_bytes <= UINTPTR_MAX - x && b_bytes <= UINTPTR_MAX - y
           && (x + a_bytes <= y || y + b_bytes <= x);
}

int nqs_debug_cached_matrix(uint32_t count, uint32_t columns,
                             uint64_t *rows, size_t row_words,
                             uint64_t *masks, size_t mask_words,
                             uint64_t limit, int32_t allocations, uint64_t *xors) {
    if (!geometry(count, columns) || allocations < -1 || allocations > 2) return 0;
    cached_matrix s = {.count = count, .columns = columns, .rows = rows,
                       .masks = masks, .limit = limit, .allocations = allocations};
    s.rw = (columns + 63) / 64; s.mw = (count + 63) / 64;
    if (row_words != (size_t)count * s.rw || mask_words != (size_t)count * s.mw
        || !disjoint(rows, row_words * 8, masks, mask_words * 8)
        || !disjoint(rows, row_words * 8, xors, 8)
        || !disjoint(masks, mask_words * 8, xors, 8)) return 0;
    int code = eliminate(&s);
    *xors = s.xors;
    return code;
}

int nqs_debug_matrix_counts(nqs_context *ctx, uint64_t *counts, size_t length) {
    if (!ctx || !counts || length != 3
        || !atomic_load_explicit(&ctx->finished, memory_order_acquire)) return 0;
    counts[0] = NQS_MATRIX_CACHE;
    counts[1] = ctx->matrix_cached_runs; counts[2] = ctx->matrix_cached_xors;
    return 1;
}
