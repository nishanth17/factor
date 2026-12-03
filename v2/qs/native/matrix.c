#include "matrix.h"
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>

#ifndef MATRIX_NEON
#define MATRIX_NEON 0
#endif
#if MATRIX_NEON
#include <arm_neon.h>
#endif

enum { OK, YIELD, CANCEL, INVALID };
enum { FINISHED, TIMED, DEPENDENCY, STOPPED };
enum { REGISTER, RESTORE, READY, FAILED };

struct matrix_context {
    matrix_hooks hooks;
    matrix_progress progress;
    uint32_t row_count, columns, originals, row_words, mask_words, highest;
    uint32_t phase, registered, restored, expected_pivots;
    uint64_t restored_nonzeros;
    size_t bytes, row_bytes, mask_bytes, pivot_bytes;
    uint64_t *rows, *masks;
    uint32_t *pivots;
};

static _Atomic size_t live_bytes;
uint32_t matrix_abi(void) { return 1; }
uint32_t matrix_neon(void) { return MATRIX_NEON; }
size_t matrix_live_bytes(void) { return atomic_load(&live_bytes); }
size_t matrix_bytes(const matrix_context *s) { return s ? s->bytes : 0; }

static int product(size_t a, size_t b, size_t *out) {
    if (b && a > SIZE_MAX / b) return 0;
    *out = a * b;
    return 1;
}

static int source(const void *pointer, size_t size, size_t alignment) {
    return pointer && (uintptr_t)pointer % alignment == 0
        && size <= UINTPTR_MAX - (uintptr_t)pointer;
}

static int disjoint(const void *a, size_t a_bytes, const void *b,
                      size_t b_bytes) {
    uintptr_t x = (uintptr_t)a, y = (uintptr_t)b;
    return a_bytes <= UINTPTR_MAX - x && b_bytes <= UINTPTR_MAX - y
        && (!a_bytes || !b_bytes || x + a_bytes <= y || y + b_bytes <= x);
}

static int external(const matrix_context *s, const void *p, size_t bytes,
                      size_t alignment) {
    return source(p, bytes, alignment)
        && disjoint(p, bytes, s, sizeof(*s))
        && disjoint(p, bytes, s->rows, s->row_bytes)
        && disjoint(p, bytes, s->masks, s->mask_bytes)
        && disjoint(p, bytes, s->pivots, s->pivot_bytes);
}

static int refused(matrix_context *s) {
    if (s) s->phase = FAILED;
    return INVALID;
}

static int tile(const matrix_context *s, uint32_t count) {
    return count && count <= 64
        && (uint64_t)count * (s->row_words + s->mask_words) <= 65536;
}

static uint32_t bit_length(const uint64_t *row, uint32_t words) {
    while (words && !row[words - 1]) --words;
    return words ? 64 * words - (uint32_t)__builtin_clzll(row[words - 1]) : 0;
}

static int fits(const uint64_t *row, uint32_t words, uint32_t bits) {
    return bit_length(row, words) <= bits;
}

static uint32_t pivot_bit(const matrix_context *s, const uint64_t *row,
                           uint32_t length) {
    if (s->highest) return length - 1;
    uint32_t index = 0;
    while (!row[index]) ++index;
    return 64 * index + (uint32_t)__builtin_ctzll(row[index]);
}

static void *allocate(matrix_context *s, size_t bytes, int *remaining) {
    if (!*remaining) return NULL;
    if (*remaining > 0) --*remaining;
    void *pointer = malloc(bytes);
    if (pointer) {
        s->bytes += bytes;
        atomic_fetch_add(&live_bytes, bytes);
    }
    return pointer;
}

void matrix_destroy(matrix_context *s) {
    if (!s) return;
    atomic_fetch_sub(&live_bytes, s->bytes);
    free(s->rows);
    free(s->masks);
    free(s->pivots);
    free(s);
}

matrix_context *matrix_create(const matrix_hooks *hooks,
                       uint32_t rows, uint32_t columns, uint32_t originals,
                       unsigned highest, int fail_after) {
    if (!hooks || !hooks->context || !hooks->stop || !hooks->clock
        || !rows || rows > 65536 || columns > 100001
        || !originals || originals > 65536 || highest > 1 || fail_after < -1)
        return NULL;
    uint32_t row_words = columns ? (columns + 63) / 64 : 1;
    uint32_t mask_words = (originals + 63) / 64;
    size_t row_cells, mask_cells, row_bytes, mask_bytes, pivot_bytes;
    if (!product(rows, row_words, &row_cells)
        || !product(rows, mask_words, &mask_cells)
        || !product(row_cells, 8, &row_bytes)
        || !product(mask_cells, 8, &mask_bytes)
        || !product(columns ? columns : 1, 4, &pivot_bytes)
        || row_bytes > SIZE_MAX - mask_bytes
        || row_bytes + mask_bytes > SIZE_MAX - pivot_bytes
        || row_bytes + mask_bytes + pivot_bytes > SIZE_MAX - sizeof(matrix_context))
        return NULL;
    if (!fail_after) return NULL;
    if (fail_after > 0) --fail_after;
    matrix_context *s = calloc(1, sizeof(*s));
    if (!s) return NULL;
    s->bytes = sizeof(*s);
    atomic_fetch_add(&live_bytes, s->bytes);
    s->hooks = *hooks;
    s->row_count = rows;
    s->columns = columns;
    s->originals = originals;
    s->row_words = row_words;
    s->mask_words = mask_words;
    s->highest = highest;
    s->row_bytes = row_bytes;
    s->mask_bytes = mask_bytes;
    s->pivot_bytes = pivot_bytes;
    s->rows = allocate(s, row_bytes, &fail_after);
    s->masks = allocate(s, mask_bytes, &fail_after);
    s->pivots = allocate(s, pivot_bytes, &fail_after);
    if (!s->rows || !s->masks || !s->pivots) {
        matrix_destroy(s);
        return NULL;
    }
    memset(s->pivots, 255, pivot_bytes);
    return s;
}

int matrix_register(matrix_context *s, uint32_t first, uint32_t count,
                 const uint64_t *rows, const uint64_t *masks) {
    if (!s || s->phase != REGISTER || first != s->registered
        || !tile(s, count) || count > s->row_count - first
        || !external(s, rows, (size_t)count * s->row_words * 8,
                      _Alignof(uint64_t))
        || !external(s, masks, (size_t)count * s->mask_words * 8,
                      _Alignof(uint64_t))) return refused(s);
    for (uint32_t i = 0; i < count; ++i)
        if (!fits(rows + (size_t)i * s->row_words, s->row_words, s->columns)
            || !fits(masks + (size_t)i * s->mask_words, s->mask_words,
                      s->originals)) return refused(s);
    memcpy(s->rows + (size_t)first * s->row_words, rows,
           (size_t)count * s->row_words * 8);
    memcpy(s->masks + (size_t)first * s->mask_words, masks,
           (size_t)count * s->mask_words * 8);
    s->registered += count;
    return OK;
}

int matrix_restore_begin(matrix_context *s, uint32_t next, unsigned pending,
                uint32_t count,
                uint64_t xors, uint64_t nonzeros, uint64_t peak) {
    if (!s || s->phase != REGISTER || s->registered != s->row_count
        || next > s->row_count || count > next || count > s->columns
        || pending > 1 || (next == s->row_count && pending)
        || nonzeros > peak || peak > (uint64_t)s->row_count * s->columns
        || xors > (uint64_t)s->row_count * s->columns) return refused(s);
    s->expected_pivots = count;
    s->progress.next_row = next;
    s->progress.pending = pending;
    s->progress.xors = xors;
    s->progress.pivot_nonzeros = nonzeros;
    s->progress.peak_nonzeros = peak;
    s->phase = RESTORE;
    return OK;
}

int matrix_restore_pivots(matrix_context *s, uint32_t first, uint32_t count,
                const uint32_t *bits, const uint64_t *rows,
                const uint64_t *masks) {
    if (!s || s->phase != RESTORE || first != s->restored
        || !tile(s, count) || count > s->expected_pivots - first
        || !external(s, bits, (size_t)count * 4, _Alignof(uint32_t))
        || !external(s, rows, (size_t)count * s->row_words * 8,
                      _Alignof(uint64_t))
        || !external(s, masks, (size_t)count * s->mask_words * 8,
                      _Alignof(uint64_t))) return refused(s);
    for (uint32_t i = 0; i < count; ++i) {
        const uint64_t *row = rows + (size_t)i * s->row_words;
        uint32_t length = bit_length(row, s->row_words);
        if (bits[i] >= s->columns || !length || length > s->columns
            || pivot_bit(s, row, length) != bits[i]
            || !fits(masks + (size_t)i * s->mask_words, s->mask_words,
                      s->originals) || s->pivots[bits[i]] != UINT32_MAX)
            return refused(s);
        s->pivots[bits[i]] = first + i;
        for (uint32_t j = 0; j < s->row_words; ++j)
            s->restored_nonzeros += (uint32_t)__builtin_popcountll(row[j]);
    }
    memcpy(s->rows + (size_t)first * s->row_words, rows,
           (size_t)count * s->row_words * 8);
    memcpy(s->masks + (size_t)first * s->mask_words, masks,
           (size_t)count * s->mask_words * 8);
    s->restored += count;
    return OK;
}

int matrix_restore_finish(matrix_context *s, const uint64_t *pending_row,
                        const uint64_t *pending_mask) {
    if (!s || s->phase != RESTORE || s->restored != s->expected_pivots
        || s->restored_nonzeros != s->progress.pivot_nonzeros)
        return refused(s);
    if (s->progress.pending) {
        if (!external(s, pending_row, (size_t)s->row_words * 8,
                       _Alignof(uint64_t))
            || !external(s, pending_mask, (size_t)s->mask_words * 8,
                           _Alignof(uint64_t))
            || !fits(pending_row, s->row_words, s->columns)
            || !fits(pending_mask, s->mask_words, s->originals))
            return refused(s);
        uint32_t next = s->progress.next_row;
        memcpy(s->rows + (size_t)next * s->row_words, pending_row,
               (size_t)s->row_words * 8);
        memcpy(s->masks + (size_t)next * s->mask_words, pending_mask,
               (size_t)s->mask_words * 8);
    }
    s->phase = READY;
    return OK;
}

static void xor_words(uint64_t *target, const uint64_t *source,
                       uint32_t words) {
    uint32_t i = 0;
#if MATRIX_NEON
    for (; i + 1 < words; i += 2)
        vst1q_u64(target + i, veorq_u64(vld1q_u64(target + i),
                                       vld1q_u64(source + i)));
#endif
    for (; i < words; ++i) target[i] ^= source[i];
}

/* Packed Gaussian elimination over GF(2). A pivot removes its leading
 * bit with XOR while the same operation updates the row-selection mask.
 * A zero arithmetic row yields a dependency in the input rows. */
int matrix_step(matrix_context *s, uint64_t slice_ns) {
    if (!s || s->phase != READY || !slice_ns || slice_ns > 1000000)
        return refused(s);
    uint64_t began = s->hooks.clock(s->hooks.context);
    if (!began) return INVALID;
    uint32_t actions = 0, words = 0;
    while (s->progress.next_row < s->row_count) {
        if (s->hooks.stop(s->hooks.context)) {
            s->progress.reason = STOPPED;
            return CANCEL;
        }
        if (actions == 64 || words >= 65536) {
            uint64_t now = s->hooks.clock(s->hooks.context);
            if (now < began) return INVALID;
            if (now - began >= slice_ns) {
                s->progress.reason = TIMED;
                return YIELD;
            }
            actions = words = 0;
        }
        uint32_t current = s->progress.next_row;
        uint64_t *row = s->rows + (size_t)current * s->row_words;
        uint64_t *mask = s->masks + (size_t)current * s->mask_words;
        s->progress.pending = 1;
        uint32_t length = bit_length(row, s->row_words);
        uint32_t provenance = bit_length(mask, s->mask_words);
        if (!length) {
            /* The original zero-row reservation and independent kernel check
               stay in Python. A refused check leaves this row unpaid. */
            s->progress.reason = DEPENDENCY;
            s->progress.waiting = 1;
            return YIELD;
        }
        s->progress.work += (uint64_t)length + provenance + 1;
        uint32_t bit = pivot_bit(s, row, length);
        uint32_t previous = s->pivots[bit];
        if (previous == UINT32_MAX) {
            s->pivots[bit] = current;
            for (uint32_t i = 0; i < s->row_words; ++i)
                s->progress.pivot_nonzeros +=
                    (uint32_t)__builtin_popcountll(row[i]);
            if (s->progress.pivot_nonzeros > s->progress.peak_nonzeros)
                s->progress.peak_nonzeros = s->progress.pivot_nonzeros;
            s->progress.pending = 0;
            ++s->progress.next_row;
        } else {
            const uint64_t *before = s->rows + (size_t)previous * s->row_words;
            const uint64_t *prior = s->masks + (size_t)previous * s->mask_words;
            uint32_t row_length = bit_length(before, s->row_words);
            uint32_t mask_length = bit_length(prior, s->mask_words);
            uint32_t row_width = ((length > row_length ? length : row_length) + 63) / 64;
            uint32_t mask_width = ((provenance > mask_length ? provenance : mask_length) + 63) / 64;
            xor_words(row, before, row_width);
            xor_words(mask, prior, mask_width);
            words += row_width + mask_width;
            ++s->progress.xors;
        }
        ++actions;
    }
    s->progress.reason = FINISHED;
    return OK;
}

int matrix_accept_dependency(matrix_context *s) {
    if (!s || s->phase != READY || !s->progress.waiting
        || s->progress.next_row >= s->row_count) return refused(s);
    s->progress.waiting = s->progress.pending = 0;
    ++s->progress.next_row;
    return OK;
}

const matrix_progress *matrix_info(const matrix_context *s) {
    return s ? &s->progress : NULL;
}
const uint64_t *matrix_rows(const matrix_context *s) { return s ? s->rows : NULL; }
const uint64_t *matrix_masks(const matrix_context *s) { return s ? s->masks : NULL; }
const uint32_t *matrix_pivots(const matrix_context *s) { return s ? s->pivots : NULL; }
