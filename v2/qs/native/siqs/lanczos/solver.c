#include "internal.h"

static uint32_t maximum(uint32_t a, uint32_t b) { return a > b ? a : b; }
static uint64_t read_le(const unsigned char *p) {
    uint64_t x = 0;
    for (unsigned k = 0; k < 8; ++k) x |= (uint64_t)p[k] << (8 * k);
    return x;
}
static int valid_options(const lanczos_options *o) {
    return o && o->right_kernel <= 4 && o->inner_kernel <= 5 && o->layout <= 2
        && o->heavy_rows <= 64 && ((o->layout == 2) == (o->heavy_rows > 0))
        && o->recovery_steps <= 4 && o->recovery_mode <= 1
        && (!o->recovery_mode || o->recovery_steps) && o->update_mode <= 1
        && o->recovery_pruning <= 1 && (!o->recovery_pruning || o->recovery_mode)
        && o->correction_space <= 1 && o->heavy_kernel <= 1
        && (!o->heavy_kernel || o->layout == 2) && o->gram_mode <= 1
        && o->bucket_fold <= 1 && (!o->bucket_fold || (o->inner_kernel > 0 && o->inner_kernel < 5))
        && o->transpose_mode <= 1 && (!o->transpose_mode || o->inner_kernel == 5)
        && o->inverse_mode <= 1;
}
static int working_register(lanczos_context *s, const lanczos_input *in) {
    if (in->identity_lift && in->working_from_bits
        && in->original_rows == in->working_rows
        && in->original_cols == in->working_cols
        && in->original_bytes == in->working_bytes
        && in->original == in->working) {
        /* Original registration already owns validated canonical coordinates
         * from these exact immutable bytes. Only the canonical CSC arrays
         * are shared; optional working layouts get their own storage. */
        s->working = s->original;
        s->shared_operator = 1;
        return LANCZOS_OK;
    }
    if (in->working_from_bits)
        return lanczos_sparse_build(s, &s->working, in->working_rows, in->working_cols,
                                in->working, in->working_bytes);
    lanczos_sparse *a = &s->working;
    if (in->work_offset_count != (size_t)in->working_cols + 1 || in->work_index_count != in->work_nnz
        || !in->work_offsets || (in->work_nnz && !in->work_indices)
        || in->work_offsets[0] || in->work_offsets[in->working_cols] != in->work_nnz
        || in->work_nnz > (uint64_t)in->working_rows * in->working_cols)
        return s->error = LANCZOS_INVALID;
    if (lanczos_charge(s, 2 * (in->work_nnz + in->working_cols), 0, 0, 0, 0, 0, 0)) return s->error;
    a->m = in->working_rows; a->n = in->working_cols; a->nnz = in->work_nnz;
    a->offsets = lanczos_allocate(s, (size_t)a->n + 1, 8);
    a->indices = lanczos_allocate(s, a->nnz, sizeof(uint32_t));
    if (!a->offsets || !a->indices) return s->error;
    for (uint32_t j = 0; j < a->n; ++j) {
        if (!(j % 128) && lanczos_poll(s)) return s->error;
        if (in->work_offsets[j] > in->work_offsets[j + 1] || in->work_offsets[j + 1] > a->nnz)
            return s->error = LANCZOS_INVALID;
        uint32_t previous = 0;
        for (uint64_t k = in->work_offsets[j]; k < in->work_offsets[j + 1]; ++k) {
            uint32_t row = in->work_indices[k];
            if (row >= a->m || (k > in->work_offsets[j] && row <= previous)) return s->error = LANCZOS_INVALID;
            previous = row;
        }
    }
    memcpy(a->offsets, in->work_offsets, ((size_t)a->n + 1) * 8);
    if (a->nnz) memcpy(a->indices, in->work_indices, (size_t)a->nnz * sizeof(uint32_t));
    return LANCZOS_OK;
}
static int check_contract(lanczos_context *s, const lanczos_input *in) {
    uint64_t *residual = s->row_scratch;
    uint64_t *seen = s->row_scratch + s->scratch_count;
    memset(seen, 0, (size_t)s->original.m * 8);
    int identity = s->shared_operator && s->identity_lift;
    for (uint32_t i = 0; i < s->working.m; ++i) {
        uint32_t old = in->constraint_map[i];
        if (old >= s->original.m || seen[old]) return s->error = LANCZOS_INVALID;
        seen[old] = 1; s->constraint_map[i] = old;
        identity &= old == i;
    }
    /* With identity lifting and constraint map, sharing the same canonical
     * operator proves F L = F. Other maps still require the full check below. */
    if (identity) return lanczos_poll(s);
    for (uint32_t j = 0; j < s->working.n; ++j) {
        if (!(j % 128) && lanczos_poll(s)) return s->error;
        memset(residual, 0, (size_t)s->original.m * 8);
        uint64_t lo = s->identity_lift ? j : s->lift.offsets[j];
        uint64_t hi = s->identity_lift ? (uint64_t)j + 1 : s->lift.offsets[j + 1];
        if (lo == hi) return s->error = LANCZOS_INVALID;
        for (uint64_t k = lo; k < hi; ++k) {
            uint32_t col = s->identity_lift ? j : s->lift.indices[k];
            for (uint64_t z = s->original.offsets[col]; z < s->original.offsets[col + 1]; ++z) {
                if (!(z % 1024) && lanczos_poll(s)) return s->error;
                residual[s->original.indices[z]] ^= 1;
            }
        }
        /* Toggle the retained working constraints in original coordinates;
         * any remaining bit also detects a nonzero omitted constraint. */
        for (uint64_t k = s->working.offsets[j]; k < s->working.offsets[j + 1]; ++k)
            residual[s->constraint_map[s->working.indices[k]]] ^= 1;
        for (uint32_t i = 0; i < s->original.m; ++i)
            if (residual[i]) return s->error = LANCZOS_INVALID;
    }
    return LANCZOS_OK;
}
lanczos_context *lanczos_open(const lanczos_input *in, const lanczos_options *opt, uint32_t width,
                    uint64_t seed, uint32_t target, const uint64_t limits[7],
                    const uint64_t used[7], uint64_t memory, lanczos_poll_fn poll,
                    void *arg, int64_t fail_after, int *status, lanczos_snapshot *attempt) {
    if (status) *status = LANCZOS_INVALID;
    if (attempt) memset(attempt, 0, sizeof(*attempt));
    if (!status || !in || !limits || !used || !valid_options(opt) || !width || width > 64
        || !target || target > 256 || limits[STARTS] > 1024 || in->original_rows > 100001 || in->working_rows > 100001
        || in->original_cols > 65536 || in->working_cols > 65536 || in->identity_lift > 1
        || in->working_from_bits > 1 || in->map_count != in->working_rows || (in->map_count && !in->constraint_map)
        || (in->identity_lift && in->working_cols != in->original_cols)
        || memory < sizeof(lanczos_context)) return NULL;
    if (fail_after == 0) { *status = LANCZOS_ALLOC; return NULL; }
    lanczos_context *s = calloc(1, sizeof(*s));
    if (!s) { *status = LANCZOS_ALLOC; return NULL; }
    s->fail_after = fail_after > 0 ? fail_after - 1 : -1;
    lanczos_live_add(sizeof(*s));
    s->opt = *opt; s->width = width; s->seed = seed; s->target = target;
    s->poll = poll; s->poll_arg = arg; s->memory = memory; s->bytes = s->peak = sizeof(*s);
    s->identity_lift = in->identity_lift;
    memcpy(s->limits, limits, sizeof(s->limits)); memcpy(s->used, used, sizeof(s->used));
    for (unsigned i = 0; i < 7; ++i) if (used[i] > limits[i]) s->error = LANCZOS_INVALID;
    s->dep_words = (in->original_cols + 63) / 64;
    s->scratch_count = maximum(maximum(in->original_rows, in->working_rows),
                               maximum(in->original_cols, in->working_cols));
    s->row_scratch = lanczos_allocate(s, (size_t)2 * s->scratch_count, 8);
    s->constraint_map = lanczos_allocate(s, in->working_rows, sizeof(uint32_t));
    if (!s->error) lanczos_sparse_build(s, &s->original, in->original_rows, in->original_cols, in->original, in->original_bytes);
    if (!s->error) working_register(s, in);
    if (!s->error && !s->identity_lift) lanczos_sparse_build(s, &s->lift, in->original_cols, in->working_cols, in->lift, in->lift_bytes);
    if (!s->error) check_contract(s, in);
    unsigned max_words = (maximum(in->original_cols, in->working_cols) + 63) / 64;
    s->vectors = lanczos_allocate(s, (size_t)12 * in->working_cols, 8);
    s->recovery_blocks = lanczos_allocate(s, (size_t)5 * in->working_cols, 8);
    s->lifted = lanczos_allocate(s, (size_t)5 * in->original_cols, 8);
    s->residuals = lanczos_allocate(s, (size_t)5 * maximum(in->original_rows, in->working_rows), 8);
    s->dependencies = lanczos_allocate(s, (size_t)256 * s->dep_words, 8);
    s->candidate_masks = lanczos_allocate(s, (size_t)640 * max_words, 8);
    s->independent_masks = lanczos_allocate(s, (size_t)640 * max_words, 8);
    s->pivot_masks = lanczos_allocate(s, (size_t)640 * max_words, 8);
    s->merge_masks = lanczos_allocate(s, (size_t)640 * max_words, 8);
    if (!s->error && (in->zero_count > 65536 || in->zeros_bytes != (size_t)in->zero_count * s->dep_words * 8
        || (in->zeros_bytes && !in->zeros))) s->error = LANCZOS_INVALID;
    uint64_t zero_cost = (uint64_t)in->zero_count * (in->original_cols + 1) * (1 + (in->original_rows + 63) / 64);
    if (!s->error) lanczos_charge(s, zero_cost, 0, 0, 0, 0, in->zero_count, zero_cost);
    for (unsigned i = 0; i < in->zero_count && !s->error; ++i) {
        uint64_t *candidate = s->merge_masks + (size_t)s->dep_count * s->dep_words;
        int any = 0;
        for (unsigned k = 0; k < s->dep_words; ++k) {
            candidate[k] = read_le(in->zeros + ((size_t)i * s->dep_words + k) * 8); any |= candidate[k] != 0;
        }
        if (!any || (in->original_cols % 64 && candidate[s->dep_words - 1] & ~lanczos_mask(in->original_cols % 64))) { s->error = LANCZOS_INVALID; break; }
        if (lanczos_verify(s, candidate)) break;
        if (s->dep_count < target) {
            memcpy(s->merge_masks, s->dependencies, (size_t)s->dep_count * s->dep_words * 8);
            unsigned count;
            if (lanczos_independent(s, s->merge_masks, s->dep_count + 1, s->dep_words, s->dependencies, &count)) break;
            s->dep_count = count;
        }
    }
    if (!in->original_cols) { s->phase = DONE; s->status = EMPTY; }
    else if (s->dep_count >= target) { s->phase = DONE; s->status = DEPENDENCIES; }
    else if (!s->error) lanczos_layout(s);
    *status = s->error;
    if (attempt) lanczos_snapshot_get(s, attempt);
    if (s->error) { lanczos_close(s); return NULL; }
    return s;
}
/* Homogeneous block Lanczos applies F^T*F through two sparse matrix
 * passes over GF(2). The small Gram system chooses the nonsingular
 * subblock and determines the recurrence for the next basis. */
int lanczos_step(lanczos_context *s, uint64_t *diagonal) {
    if (!s || !diagonal) return LANCZOS_INVALID;
    s->error = 0; *diagonal = 0;
    unsigned n = s->working.n, w = s->width;
    if (s->phase == DONE) return LANCZOS_OK;
    if (s->phase == INIT) {
        if (s->history_count >= s->limits[STARTS]) { s->phase = DONE; s->status = EXHAUSTED; return LANCZOS_OK; }
        if (lanczos_charge(s, 64 * (uint64_t)n, 0, 0, 0, 1, 0, 0)) return s->error;
        uint64_t *next = s->vectors + (size_t)3 * n;
        for (unsigned i = 0; i < n; ++i) {
            if (!(i % 128) && lanczos_poll(s)) return s->error;
            lanczos_seed_word(s->seed, s->history_count, i, next + i); next[i] &= lanczos_mask(w);
        }
        if (lanczos_poll(s)) return s->error;
        memcpy(s->vectors, next, (size_t)n * 8); memset(s->vectors + n, 0, (size_t)n * 8);
        s->rng_position = n; s->iteration = s->rank_sum = 0; s->phase = ITERATE;
        return LANCZOS_OK;
    }
    if (s->phase == RECOVER) return lanczos_recover(s);
    if (s->phase != ITERATE) return s->error = LANCZOS_INVARIANT;
    if (lanczos_charge(s, 0, 0, 0, 1, 0, 0, 0)) return s->error;
    uint64_t *v = s->vectors, *p = v + n, *av = v + (size_t)2 * n;
    uint64_t *fv = s->row_scratch + s->scratch_count;
    if (lanczos_apply(s, &s->working, 0, v, w, fv, 1) || lanczos_apply(s, &s->working, 1, fv, w, av, 1)) return s->error;
    uint64_t gram[64], squared[64], inverse[64], mixed[64], c[64], gd[64];
    int shorter = s->opt.gram_mode && s->working.m < n;
    if (lanczos_inner(s, shorter ? fv : v, shorter ? fv : av, shorter ? s->working.m : n,
                 w, w, s->opt.inner_kernel, s->opt.bucket_fold, s->opt.transpose_mode, gram)) return s->error;
    uint64_t diag; uint32_t rank;
    if (lanczos_inverse(s, gram, w, s->opt.inverse_mode, &diag, inverse, &rank)) return s->error;
    if (!rank) {
        if (lanczos_poll(s)) return s->error;
        s->terminal = 0;
        for (unsigned i = 0; i < n; ++i) if (av[i]) s->terminal = 1;
        s->phase = RECOVER; return LANCZOS_OK;
    }
    if (s->rank_sum + rank > n) return s->error = LANCZOS_INVARIANT;
    if (lanczos_inner(s, av, av, n, w, w, s->opt.inner_kernel, s->opt.bucket_fold, s->opt.transpose_mode, squared)) return s->error;
    uint64_t complement = lanczos_mask(w) ^ diag;
    for (unsigned i = 0; i < w; ++i) { mixed[i] = (squared[i] & diag) ^ (gram[i] & complement); gd[i] = gram[i] & diag; }
    if (lanczos_right(s, inverse, w, mixed, w, w, s->opt.right_kernel, c)) return s->error;
    uint64_t *vc = v + (size_t)3 * n, *pgd = v + (size_t)4 * n, *ve = v + (size_t)5 * n;
    uint64_t *vn = v + (size_t)6 * n, *pn = v + (size_t)7 * n;
    if (s->opt.update_mode) {
        if (lanczos_fused(s, av, c, gd, inverse, diag, vn, pn)) return s->error;
    } else {
        if (lanczos_right(s, v, n, c, w, w, s->opt.right_kernel, vc)
            || lanczos_right(s, p, n, gd, w, w, s->opt.right_kernel, pgd)
            || lanczos_right(s, v, n, inverse, w, w, s->opt.right_kernel, ve)
            || lanczos_charge(s, 8 * (uint64_t)n, 0, 0, 0, 0, 0, 0)) return s->error;
        for (unsigned i = 0; i < n; ++i) {
            if (!(i % 128) && lanczos_poll(s)) return s->error;
            vn[i] = (av[i] & diag) ^ (v[i] & complement) ^ vc[i] ^ pgd[i];
            pn[i] = ve[i] ^ (p[i] & complement);
        }
    }
    if (lanczos_poll(s)) return s->error;
    memcpy(v, vn, (size_t)n * 8); memcpy(p, pn, (size_t)n * 8);
    ++s->iteration; s->rank_sum += rank; ++s->proof[5]; *diagonal = diag;
    return LANCZOS_OK;
}
