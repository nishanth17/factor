#ifndef FACTOR_LANCZOS_INTERNAL_H
#define FACTOR_LANCZOS_INTERNAL_H
#include "api.h"
#include <stdlib.h>
#include <string.h>
#include <limits.h>

/* Status is orthogonal to the last committed phase. Refused transactions
 * leave V/P, output dependencies and history untouched; spent counters stay. */
enum { LANCZOS_OK, LANCZOS_INVALID, LANCZOS_ALLOC, LANCZOS_STOP, LANCZOS_INVARIANT, LANCZOS_LIMIT };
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
} lanczos_sparse;
struct lanczos_context {
    lanczos_sparse original, working, lift;
    lanczos_options opt;
    uint32_t width, target, dep_words, phase, terminal, status, dep_count;
    uint32_t identity_lift, scratch_count;
    uint64_t seed, iteration, rank_sum, rng_position, history_count;
    uint64_t used[7], limits[7], proof[8], bytes, peak, memory, error_counter;
    int error;
    int64_t fail_after;
    lanczos_poll_fn poll;
    void *poll_arg;
    uint64_t *vectors, *row_scratch, *recovery_blocks, *lifted, *residuals;
    uint64_t *dependencies, *candidate_masks, *independent_masks, *pivot_masks, *merge_masks;
    uint32_t *constraint_map;
    lanczos_history history[1024];
    uint32_t shared_operator;
};
void lanczos_live_add(uint64_t);
/* Lookup kernels use this per group and coordinate. Keep the exact width64
 * case visible to the compiler rather than calling across translation units. */
static inline uint64_t lanczos_mask(uint32_t width) {
    return width == 64 ? UINT64_MAX : (UINT64_C(1) << width) - 1;
}
int lanczos_poll(lanczos_context *);
int lanczos_charge(lanczos_context *, uint64_t, uint64_t, uint64_t, uint64_t,
               uint64_t, uint64_t, uint64_t);
void lanczos_release(lanczos_context *, void *, size_t);
void *lanczos_allocate(lanczos_context *, size_t, size_t);
int lanczos_sparse_build(lanczos_context *, lanczos_sparse *, uint32_t, uint32_t,
                     const unsigned char *, size_t);
void lanczos_sparse_close(lanczos_sparse *);
int lanczos_layout(lanczos_context *);
int lanczos_apply(lanczos_context *, const lanczos_sparse *, int, const uint64_t *,
              uint32_t, uint64_t *, int);
int lanczos_lift(lanczos_context *, const uint64_t *, uint32_t, uint64_t *);
int lanczos_independent(lanczos_context *, const uint64_t *, uint32_t, uint32_t,
                    uint64_t *, uint32_t *);
int lanczos_verify(lanczos_context *, const uint64_t *);
int lanczos_fused(lanczos_context *, const uint64_t *, const uint64_t *, const uint64_t *, const uint64_t *, uint64_t, uint64_t *, uint64_t *);
int lanczos_recover(lanczos_context *);
void lanczos_seed_word(uint64_t, uint64_t, uint64_t, uint64_t *);
#endif
