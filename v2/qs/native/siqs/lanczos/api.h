#ifndef FACTOR_D1_API_H
#define FACTOR_D1_API_H
#include <stdint.h>
#include <stddef.h>

typedef struct d1_context d1_context;
typedef int (*d1_poll_fn)(void *);
/* Counters use the same order as lanczos_budget.COUNTERS. */
typedef struct {
    uint32_t original_rows, original_cols, working_rows, working_cols;
    const unsigned char *original, *working, *lift;
    size_t original_bytes, working_bytes, lift_bytes;
    const uint64_t *work_offsets;
    const uint32_t *work_indices;
    uint64_t work_nnz;
    size_t work_offset_count, work_index_count;
    uint32_t identity_lift, working_from_bits;
    const unsigned char *zeros;
    size_t zeros_bytes;
    uint32_t zero_count;
    const uint32_t *constraint_map;
    size_t map_count;
} d1_input;
typedef struct {
    uint32_t right_kernel, inner_kernel, layout, heavy_rows;
    uint32_t recovery_steps, recovery_mode, update_mode, recovery_pruning;
    uint32_t correction_space, heavy_kernel, gram_mode, bucket_fold;
    uint32_t transpose_mode, inverse_mode;
} d1_options;
typedef struct {
    uint64_t start, iterations, rank_sum, rng_position;
    uint64_t isotropic_terminal, new_dependencies, powers, blocks, repeated;
} d1_history;
typedef struct {
    uint64_t used[7], proof[8];
    uint64_t iteration, rank_sum, rng_position, history_count, dependencies;
    uint64_t bytes, peak_bytes, phase, terminal, status, error_counter;
} d1_snapshot;

const char *d1_source(void);
uint32_t d1_abi(void);
uint64_t d1_live_bytes(void);
d1_context *d1_open(const d1_input *, const d1_options *, uint32_t width,
                    uint64_t seed, uint32_t target, const uint64_t limits[7],
                    const uint64_t used[7], uint64_t memory_bytes,
                    d1_poll_fn, void *, int64_t fail_after, int *status, d1_snapshot *attempt);
void d1_close(d1_context *);
int d1_account(d1_context *, const uint64_t used[7]);
int d1_begin(d1_context *);
int d1_limits(d1_context *, const uint64_t limits[7]);
int d1_snapshot_get(d1_context *, d1_snapshot *);
int d1_step(d1_context *, uint64_t *diagonal);
int d1_export(d1_context *, uint64_t *v, uint64_t *p, size_t block_count,
              uint64_t *deps, size_t dep_words, d1_history *, size_t histories);
int d1_import(d1_context *, const d1_snapshot *, const uint64_t *v,
              const uint64_t *p, size_t block_count, const uint64_t *deps,
              size_t dep_words, const d1_history *, size_t histories);
int d1_set_block(d1_context *, const uint64_t *, const uint64_t *, size_t,
                 uint32_t phase, uint32_t terminal);
int d1_product(d1_context *, uint32_t operator_id, uint32_t transpose,
               const uint64_t *, size_t input_count, uint32_t width,
               uint64_t *, size_t output_count);
int d1_right(d1_context *, const uint64_t *, size_t, const uint64_t *,
             uint32_t width, uint32_t output_width, uint32_t kernel, uint64_t *);
int d1_inner(d1_context *, const uint64_t *, const uint64_t *, size_t,
             uint32_t width, uint32_t right_width, uint32_t kernel,
             uint32_t fold, uint32_t transpose, uint64_t *);
int d1_inverse(d1_context *, const uint64_t *, uint32_t width, uint32_t compact,
               uint64_t *diagonal, uint64_t *, uint32_t *rank);
int d1_correct(d1_context *, const uint64_t *blocks, size_t block_words,
               uint32_t count, uint32_t space, uint64_t *output,
               size_t output_words, uint32_t *output_count);
int d1_coordinates(uint32_t rows, uint32_t cols, const uint32_t *pairs,
                    size_t count, unsigned char *output, size_t output_bytes);
#endif
