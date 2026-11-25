#ifndef FACTOR_QS_MATRIX_H
#define FACTOR_QS_MATRIX_H
#include <stddef.h>
#include <stdint.h>

typedef struct {
    const void *context;
    int (*stop)(const void *);
    uint64_t (*clock)(const void *);
} b5m_hooks;
typedef struct {
    uint64_t work, xors, pivot_nonzeros, peak_nonzeros;
    uint32_t next_row, pending, reason, waiting;
} b5m_progress;
typedef struct b5m_context b5m_context;

uint32_t b5m_abi(void);
uint32_t b5m_neon(void);
size_t b5m_live_bytes(void);
b5m_context *b5m_create(const b5m_hooks *hooks,
                       uint32_t rows, uint32_t columns, uint32_t originals,
                       unsigned highest, int fail_after);
void b5m_destroy(b5m_context *state);
size_t b5m_bytes(const b5m_context *state);
/* Registration/import tiles contain at most64 rows and65536 total words.
 * All input storage is external, aligned, immutable and copied before return.
 * A refused registration/import seals the private plan as failed. */
int b5m_register(b5m_context *state, uint32_t first, uint32_t count,
                 const uint64_t *rows, const uint64_t *masks);
int b5m_restore_begin(b5m_context *state, uint32_t next_row,
                unsigned pending, uint32_t pivot_count,
                uint64_t xors, uint64_t nonzeros, uint64_t peak);
int b5m_restore_pivots(b5m_context *state, uint32_t first, uint32_t count,
                const uint32_t *bits, const uint64_t *rows,
                const uint64_t *masks);
int b5m_restore_finish(b5m_context *state, const uint64_t *pending_row,
                        const uint64_t *pending_mask);
int b5m_step(b5m_context *state, uint64_t slice_ns);
int b5m_accept_dependency(b5m_context *state);
const b5m_progress *b5m_info(const b5m_context *state);
const uint64_t *b5m_rows(const b5m_context *state);
const uint64_t *b5m_masks(const b5m_context *state);
const uint32_t *b5m_pivots(const b5m_context *state);
#endif
