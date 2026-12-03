#include "internal.h"
#include <stdatomic.h>
static _Atomic uint64_t live_bytes;
uint64_t lanczos_live_bytes(void) { return atomic_load(&live_bytes); }
void lanczos_live_add(uint64_t value) { atomic_fetch_add(&live_bytes, value); }
#ifndef FACTOR_LANCZOS_SOURCE
#define FACTOR_LANCZOS_SOURCE "unidentified"
#endif
const char *lanczos_source(void) { return FACTOR_LANCZOS_SOURCE; }
uint32_t lanczos_abi(void) { return 1; }
int lanczos_poll(lanczos_context *s) {
    if (s->error) return s->error;
    if (s->poll && s->poll(s->poll_arg)) s->error = LANCZOS_STOP;
    return s->error;
}
int lanczos_charge(lanczos_context *s, uint64_t work, uint64_t ops, uint64_t small,
              uint64_t iterations, uint64_t starts, uint64_t candidates,
              uint64_t recovery) {
    uint64_t cost[7] = {work, ops, small, iterations, starts, candidates, recovery};
    if (lanczos_poll(s)) return s->error;
    for (unsigned i = 0; i < 7; ++i) {
        if (s->used[i] > s->limits[i] || cost[i] > s->limits[i] - s->used[i]) {
            s->error_counter = i;
            return s->error = LANCZOS_LIMIT;
        }
    }
    for (unsigned i = 0; i < 7; ++i) s->used[i] += cost[i];
    return LANCZOS_OK;
}
void *lanczos_allocate(lanczos_context *s, size_t count, size_t size) {
    if (s->error) return NULL;
    if (size && count > SIZE_MAX / size) { s->error = LANCZOS_INVALID; return NULL; }
    size_t bytes = count * size;
    /* Empty owners still use a real, individually releasable allocation. */
    if (!bytes) bytes = 1;
    if (bytes > UINT64_MAX - s->bytes || s->bytes + bytes > s->memory) {
        s->error_counter = 7; s->error = LANCZOS_LIMIT; return NULL;
    }
    if (s->fail_after == 0) { s->error = LANCZOS_ALLOC; return NULL; }
    if (s->fail_after > 0) --s->fail_after;
    void *p = calloc(1, bytes);
    if (!p) { s->error = LANCZOS_ALLOC; return NULL; }
    s->bytes += bytes; lanczos_live_add(bytes);
    if (s->bytes > s->peak) s->peak = s->bytes;
    return p;
}
int lanczos_account(lanczos_context *s, const uint64_t used[7]) {
    if (!s || !used) return LANCZOS_INVALID;
    for (unsigned i = 0; i < 7; ++i)
        if (used[i] < s->used[i] || used[i] > s->limits[i]) return LANCZOS_INVALID;
    memcpy(s->used, used, sizeof(s->used)); return LANCZOS_OK;
}
int lanczos_begin(lanczos_context *s) {
    if (!s) return LANCZOS_INVALID;
    s->error = 0; return LANCZOS_OK;
}
void lanczos_release(lanczos_context *s, void *p, size_t bytes) {
    if (p) {
        free(p); bytes = bytes ? bytes : 1;
        s->bytes -= bytes; atomic_fetch_sub(&live_bytes, bytes);
    }
}
int lanczos_limits(lanczos_context *s, const uint64_t limits[7]) {
    if (!s || !limits || limits[STARTS] > 1024) return LANCZOS_INVALID;
    for (unsigned i = 0; i < 7; ++i) if (limits[i] < s->limits[i]) return LANCZOS_INVALID;
    memcpy(s->limits, limits, sizeof(s->limits));
    return LANCZOS_OK;
}
int lanczos_snapshot_get(lanczos_context *s, lanczos_snapshot *out) {
    if (!s || !out) return LANCZOS_INVALID;
    memset(out, 0, sizeof(*out));
    memcpy(out->used, s->used, sizeof(s->used));
    memcpy(out->proof, s->proof, sizeof(s->proof));
    out->iteration = s->iteration; out->rank_sum = s->rank_sum;
    out->rng_position = s->rng_position; out->history_count = s->history_count;
    out->dependencies = s->dep_count; out->bytes = s->bytes; out->peak_bytes = s->peak;
    out->phase = s->phase; out->terminal = s->terminal; out->status = s->status;
    out->error_counter = s->error_counter;
    return LANCZOS_OK;
}
void lanczos_sparse_close(lanczos_sparse *a) {
    free(a->offsets); free(a->indices); free(a->row_offsets);
    free(a->columns); free(a->heavy_masks); free(a->light_offsets);
    free(a->light_indices); free(a->heavy_lane); memset(a, 0, sizeof(*a));
}
void lanczos_close(lanczos_context *s) {
    if (!s) return;
    if (s->shared_operator) {
        /* Original owns the shared canonical arrays. Working may also own
         * independent CSR/heavy-row layouts, which still need their close. */
        s->working.offsets = NULL; s->working.indices = NULL;
    }
    lanczos_sparse_close(&s->original); lanczos_sparse_close(&s->working);
    lanczos_sparse_close(&s->lift); free(s->constraint_map);
    free(s->vectors); free(s->row_scratch); free(s->recovery_blocks);
    free(s->lifted); free(s->residuals); free(s->dependencies);
    free(s->candidate_masks); free(s->independent_masks); free(s->pivot_masks); free(s->merge_masks);
    atomic_fetch_sub(&live_bytes, s->bytes);
    memset(s, 0, sizeof(*s)); free(s);
}
