#ifndef FACTOR_QS_MATRIX_H
#define FACTOR_QS_MATRIX_H
#include <stddef.h>
#include <stdint.h>

typedef struct {
    const void *context;
    int (*stop)(const void *);
    uint64_t (*clock)(const void *);
} matrix_hooks;
typedef struct {
    uint64_t work, xors, pivot_nonzeros, peak_nonzeros;
    uint32_t next_row, pending, reason, waiting;
} matrix_progress;
typedef struct matrix_context matrix_context;

uint32_t matrix_abi(void);
uint32_t matrix_neon(void);
size_t matrix_live_bytes(void);
matrix_context *matrix_create(const matrix_hooks *hooks,
                       uint32_t rows, uint32_t columns, uint32_t originals,
                       unsigned highest, int fail_after);
void matrix_destroy(matrix_context *state);
size_t matrix_bytes(const matrix_context *state);
/* Registration/import tiles contain at most64 rows and65536 total words.
 * All input storage is external, aligned, immutable and copied before return.
 * A refused registration/import seals the private plan as failed. */
int matrix_register(matrix_context *state, uint32_t first, uint32_t count,
                 const uint64_t *rows, const uint64_t *masks);
int matrix_restore_begin(matrix_context *state, uint32_t next_row,
                unsigned pending, uint32_t pivot_count,
                uint64_t xors, uint64_t nonzeros, uint64_t peak);
int matrix_restore_pivots(matrix_context *state, uint32_t first, uint32_t count,
                const uint32_t *bits, const uint64_t *rows,
                const uint64_t *masks);
int matrix_restore_finish(matrix_context *state, const uint64_t *pending_row,
                        const uint64_t *pending_mask);
int matrix_step(matrix_context *state, uint64_t slice_ns);
int matrix_accept_dependency(matrix_context *state);
const matrix_progress *matrix_info(const matrix_context *state);
const uint64_t *matrix_rows(const matrix_context *state);
const uint64_t *matrix_masks(const matrix_context *state);
const uint32_t *matrix_pivots(const matrix_context *state);
#endif
