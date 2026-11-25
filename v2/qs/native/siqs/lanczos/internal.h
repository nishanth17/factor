#ifndef FACTOR_D1_INTERNAL_H
#define FACTOR_D1_INTERNAL_H
#include "api.h"
#include <stdlib.h>
#include <string.h>
#include <limits.h>

/* Status is orthogonal to the last committed phase. Refused transactions
 * leave V/P, output dependencies and history untouched; spent counters stay. */
enum { D1_OK, D1_INVALID, D1_ALLOC, D1_STOP, D1_INVARIANT, D1_LIMIT };
enum { WORK, OPERATORS, SMALL, ITERATIONS, STARTS, CANDIDATES, RECOVERY };
enum { INIT, ITERATE, RECOVER, DONE };
enum { READY, DEPENDENCIES, EXHAUSTED, EMPTY };
typedef struct {
    uint32_t m, n;
    uint64_t nnz, *offsets;
    uint32_t *indices;
    uint64_t *row_offsets, *light_offsets;
    uint32_t *light_indices;
    unsigned char *heavy_lane;
    uint32_t *columns;
    uint32_t heavy_count, heavy[64];
    uint64_t *heavy_masks;
} d1_sparse;
struct d1_context {
    d1_sparse original, working, lift;
    d1_options opt;
    uint32_t width, target, dep_words, phase, terminal, status, dep_count;
    uint32_t identity_lift, scratch_count;
    uint64_t seed, iteration, rank_sum, rng_position, history_count;
    uint64_t used[7], limits[7], proof[8], bytes, peak, memory, error_counter;
    int error;
    int64_t fail_after;
    d1_poll_fn poll;
    void *poll_arg;
    uint64_t *vectors, *row_scratch, *recovery_blocks, *lifted, *residuals;
    uint64_t *dependencies, *candidate_masks, *independent_masks, *pivot_masks, *merge_masks;
    uint32_t *constraint_map;
    d1_history history[1024];
    uint32_t shared_operator;
};
void d1_live_add(uint64_t);
/* Lookup kernels use this per group and coordinate. Keep the exact width64
 * case visible to the compiler rather than calling across translation units. */
static inline uint64_t d1_mask(uint32_t width) {
    return width == 64 ? UINT64_MAX : (UINT64_C(1) << width) - 1;
}
int d1_poll(d1_context *);
int d1_charge(d1_context *, uint64_t, uint64_t, uint64_t, uint64_t,
               uint64_t, uint64_t, uint64_t);
void d1_release(d1_context *, void *, size_t);
void *d1_allocate(d1_context *, size_t, size_t);
int d1_sparse_build(d1_context *, d1_sparse *, uint32_t, uint32_t,
                     const unsigned char *, size_t);
void d1_sparse_close(d1_sparse *);
int d1_layout(d1_context *);
int d1_apply(d1_context *, const d1_sparse *, int, const uint64_t *,
              uint32_t, uint64_t *, int);
int d1_lift(d1_context *, const uint64_t *, uint32_t, uint64_t *);
int d1_independent(d1_context *, const uint64_t *, uint32_t, uint32_t,
                    uint64_t *, uint32_t *);
int d1_verify(d1_context *, const uint64_t *);
int d1_fused(d1_context *, const uint64_t *, const uint64_t *, const uint64_t *, const uint64_t *, uint64_t, uint64_t *, uint64_t *);
int d1_recover(d1_context *);
void d1_seed_word(uint64_t, uint64_t, uint64_t, uint64_t *);
#endif
