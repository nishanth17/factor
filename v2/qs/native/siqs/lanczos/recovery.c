#include "internal.h"

static int highest(const uint64_t *value, unsigned words) {
    while (words && !value[words - 1]) --words;
    return words ? (int)(64 * (words - 1) + 63 - __builtin_clzll(value[words - 1])) : -1;
}
int lanczos_independent(lanczos_context *s, const uint64_t *input, uint32_t count,
                    uint32_t words, uint64_t *out, uint32_t *out_count) {
    if (count > 640 || words > (65536u + 63) / 64) return s->error = LANCZOS_INVALID;
    int keys[640];
    uint64_t residue[1024];
    uint32_t rank = 0;
    for (uint32_t i = 0; i < count; ++i) {
        if (lanczos_poll(s)) return s->error;
        memcpy(residue, input + (size_t)i * words, (size_t)words * 8);
        int pivot;
        while ((pivot = highest(residue, words)) >= 0) {
            uint32_t j = 0;
            while (j < rank && keys[j] != pivot) ++j;
            if (j == rank) {
                keys[rank] = pivot;
                memcpy(s->pivot_masks + (size_t)rank * words, residue, (size_t)words * 8);
                memmove(out + (size_t)rank * words, input + (size_t)i * words, (size_t)words * 8);
                ++rank; break;
            }
            for (uint32_t k = 0; k < words; ++k) residue[k] ^= s->pivot_masks[(size_t)j * words + k];
        }
    }
    *out_count = rank;
    return LANCZOS_OK;
}
int lanczos_verify(lanczos_context *s, const uint64_t *mask) {
    uint64_t *residual = s->row_scratch;
    memset(residual, 0, (size_t)s->original.m * 8);
    for (uint32_t j = 0; j < s->original.n; ++j) {
        if (!(j % 128) && lanczos_poll(s)) return s->error;
        if ((mask[j / 64] >> (j % 64)) & 1)
            for (uint64_t k = s->original.offsets[j]; k < s->original.offsets[j + 1]; ++k) {
                if (!(k % 1024) && lanczos_poll(s)) return s->error;
                residual[s->original.indices[k]] ^= 1;
            }
    }
    for (uint32_t i = 0; i < s->original.m; ++i)
        if (residual[i]) return s->error = LANCZOS_INVARIANT;
    return LANCZOS_OK;
}
static unsigned kernel_basis(lanczos_context *s, uint32_t count, uint32_t rows,
                              uint64_t basis[320][5]) {
    unsigned columns = count * s->width, words = (columns + 63) / 64;
    uint64_t pivots[320][5] = {{0}}, row[5];
    unsigned char present[320] = {0};
    for (uint32_t i = 0; i < rows; ++i) {
        if (!(i % 128) && lanczos_poll(s)) return 0;
        memset(row, 0, sizeof(row));
        for (unsigned b = 0; b < count; ++b) {
            uint64_t word = s->residuals[(size_t)b * rows + i];
            while (word) {
                unsigned bit = b * s->width + (unsigned)__builtin_ctzll(word);
                row[bit / 64] |= UINT64_C(1) << (bit % 64); word &= word - 1;
            }
        }
        int pivot;
        while ((pivot = highest(row, words)) >= 0) {
            if (!present[pivot]) { present[pivot] = 1; memcpy(pivots[pivot], row, sizeof(row)); break; }
            for (unsigned k = 0; k < words; ++k) row[k] ^= pivots[pivot][k];
        }
    }
    unsigned free_count = 0;
    for (unsigned free = 0; free < columns; ++free) if (!present[free]) {
        if (lanczos_poll(s)) return 0;
        uint64_t *v = basis[free_count++];
        memset(v, 0, 5 * 8); v[free / 64] |= UINT64_C(1) << (free % 64);
        for (unsigned pivot = 0; pivot < columns; ++pivot) if (present[pivot]) {
            unsigned parity = 0;
            for (unsigned k = 0; k < words; ++k) parity ^= __builtin_parityll(pivots[pivot][k] & v[k]);
            if (parity) v[pivot / 64] ^= UINT64_C(1) << (pivot % 64);
        }
    }
    return free_count;
}
static uint64_t coefficient(const uint64_t vector[5], unsigned offset, unsigned width) {
    uint64_t value = vector[offset / 64] >> (offset % 64);
    if (offset % 64 && offset / 64 + 1 < 5)
        value |= vector[offset / 64 + 1] << (64 - offset % 64);
    return value & lanczos_mask(width);
}
int lanczos_correct(lanczos_context *s, const uint64_t *blocks, size_t block_words,
               uint32_t count, uint32_t space, uint64_t *output,
               size_t output_words, uint32_t *output_count) {
    if (!s || !count || count > 5 || space > 1 || !output_count
        || block_words != (size_t)count * s->working.n
        || output_words < (size_t)count * s->width * s->dep_words
        || (block_words && !blocks) || (output_words && !output))
        return s ? (s->error = LANCZOS_INVALID) : LANCZOS_INVALID;
    uint64_t mask = lanczos_mask(s->width);
    for (size_t i = 0; i < block_words; ++i) if (blocks[i] & ~mask) return s->error = LANCZOS_INVALID;
    ++s->proof[7];
    uint64_t columns = count * s->width;
    uint64_t n = space ? s->working.n : s->original.n;
    uint64_t m = space ? s->working.m : s->original.m;
    uint64_t n0 = s->original.n, m0 = s->original.m;
    uint64_t cw = 1 + (columns + 63) / 64, rw = 1 + (n + 63) / 64;
    uint64_t cost, small;
    int simple = !space && !s->opt.recovery_mode && count == 1;
    if (simple) {
        cost = s->width * (n0 + 1) * (1 + (m0 + 63) / 64);
        if (lanczos_charge(s, cost, 0, 0, 0, 0, s->width, cost)) return s->error;
    } else {
        uint64_t elimination = 4 * (m + columns) * columns * cw;
        uint64_t reconstruction, independence, operator_cost;
        if (!space) {
            reconstruction = 8 * columns * (n + 1) * (count + rw + (m + 63) / 64);
            independence = 4 * columns * columns * rw;
            operator_cost = 2 * count * (s->original.nnz + n + m);
            if (!s->identity_lift) operator_cost += 2 * count * (s->lift.nnz + s->lift.m + s->lift.n);
        } else {
            uint64_t ow = 1 + (n0 + 63) / 64;
            reconstruction = 8 * columns * ((n + 1) * (count + rw) + (n0 + 1) * (ow + (m0 + 63) / 64));
            independence = 4 * columns * columns * (rw + ow);
            uint64_t batches = (columns + 63) / 64;
            operator_cost = 2 * count * (s->working.nnz + n + m) + batches * n;
            if (!s->identity_lift) operator_cost += 2 * batches * (s->lift.nnz + s->lift.m + s->lift.n) - batches * n;
        }
        cost = elimination + reconstruction + independence; small = elimination;
        if (lanczos_charge(s, cost, 0, small, 0, 0, columns, cost + operator_cost)) return s->error;
    }
    const uint64_t *candidates = blocks;
    for (uint32_t b = 0; b < count; ++b) {
        if (!space) {
            if (lanczos_lift(s, blocks + (size_t)b * s->working.n, s->width, s->lifted + (size_t)b * n)) return s->error;
            candidates = s->lifted;
        }
        const lanczos_sparse *a = space ? &s->working : &s->original;
        if (lanczos_apply(s, a, 0, candidates + (size_t)b * n, s->width, s->residuals + (size_t)b * m, 0)) return s->error;
    }
    if (simple) {
        cost = (m + s->width) * s->width * s->width;
        if (lanczos_charge(s, cost, 0, cost, 0, 0, 0, cost)) return s->error;
    }
    uint64_t basis[320][5] = {{0}};
    unsigned free_count = kernel_basis(s, count, (uint32_t)m, basis);
    if (s->error) return s->error;
    unsigned words = (unsigned)((n + 63) / 64), produced = 0;
    uint64_t *masks = s->candidate_masks;
    memset(masks, 0, (size_t)free_count * words * 8);
    for (unsigned k = 0; k < free_count; ++k) {
        uint64_t selections[5];
        for (unsigned b = 0; b < count; ++b) selections[b] = coefficient(basis[k], b * s->width, s->width);
        uint64_t *out = masks + (size_t)produced * words;
        memset(out, 0, words * 8);
        int nonzero = 0;
        for (uint32_t i = 0; i < n; ++i) {
            if (!(i % 128) && lanczos_poll(s)) return s->error;
            unsigned parity = 0;
            for (unsigned b = 0; b < count; ++b)
                parity ^= __builtin_parityll(candidates[(size_t)b * n + i] & selections[b]);
            if (parity) { out[i / 64] |= UINT64_C(1) << (i % 64); nonzero = 1; }
        }
        if (nonzero) ++produced;
    }
    unsigned rank = 0;
    if (lanczos_independent(s, masks, produced, words, s->independent_masks, &rank)) return s->error;
    if (space) {
        produced = 0;
        for (unsigned start = 0; start < rank; start += 64) {
            unsigned batch = rank - start < 64 ? rank - start : 64;
            uint64_t *packed = s->vectors + (size_t)10 * s->working.n;
            memset(packed, 0, (size_t)n * 8);
            for (unsigned lane = 0; lane < batch; ++lane)
                for (uint32_t i = 0; i < n; ++i)
                    if ((s->independent_masks[(size_t)(start + lane) * words + i / 64] >> (i % 64)) & 1)
                        packed[i] |= UINT64_C(1) << lane;
            if (lanczos_lift(s, packed, batch, s->lifted)) return s->error;
            for (unsigned lane = 0; lane < batch; ++lane) {
                uint64_t *out = masks + (size_t)produced * s->dep_words;
                memset(out, 0, s->dep_words * 8); int nonzero = 0;
                for (uint32_t i = 0; i < n0; ++i)
                    if ((s->lifted[i] >> lane) & 1) { out[i / 64] |= UINT64_C(1) << (i % 64); nonzero = 1; }
                if (nonzero) ++produced;
            }
        }
        if (lanczos_independent(s, masks, produced, s->dep_words, output, &rank)) return s->error;
    } else if (rank && s->dep_words) memmove(output, s->independent_masks, (size_t)rank * s->dep_words * 8);
    for (unsigned i = 0; i < rank; ++i)
        if (lanczos_verify(s, output + (size_t)i * s->dep_words)) return s->error;
    *output_count = rank;
    return lanczos_poll(s);
}
static int recovery_power(lanczos_context *s, const uint64_t *input, uint64_t *out) {
    const lanczos_sparse *f = &s->working;
    if (lanczos_charge(s, 0, 0, 0, 0, 0, 0, 262144 + 4096 * (f->nnz + f->m + f->n))) return s->error;
    uint64_t *middle = s->row_scratch + s->scratch_count;
    if (lanczos_apply(s, f, 0, input, s->width, middle, 1)) return s->error;
    return lanczos_apply(s, f, 1, middle, s->width, out, 1);
}
static int nonzero(const uint64_t *p, size_t n) {
    for (size_t i = 0; i < n; ++i) if (p[i]) return 1;
    return 0;
}
/* A null vector of F^T*F over GF(2) need not be a null vector of F.
 * Recover combinations in the kernel of F and verify their relation
 * masks against the original sparse matrix before publication. */
int lanczos_recover(lanczos_context *s) {
    ++s->proof[6];
    uint32_t n = s->working.n, words = s->dep_words;
    unsigned powers = 0, blocks = 1, repeated = 0, count = 0;
    uint64_t *all = s->recovery_blocks;
    memcpy(all, s->vectors, (size_t)n * 8);
    uint64_t *corrected = s->candidate_masks;
    /* Dependencies use their own retained mask buffer; numerical vector slots
     * are not large enough for 320 long selection masks. */
    uint64_t *merged = s->merge_masks;
    memcpy(merged, s->dependencies, (size_t)s->dep_count * words * 8);
    unsigned merged_count = s->dep_count;
    if (s->opt.recovery_mode) {
        if (s->terminal) for (unsigned k = 0; k < s->opt.recovery_steps; ++k) {
            uint64_t *next = all + (size_t)blocks * n;
            if (recovery_power(s, all + (size_t)(blocks - 1) * n, next)) return s->error;
            ++powers;
            if (!nonzero(next, n)) break;
            if (s->opt.recovery_pruning) {
                uint64_t cost = 2 * (uint64_t)blocks * (n + 1);
                if (lanczos_charge(s, cost, 0, 0, 0, 0, 0, cost)) return s->error;
                for (unsigned b = 0; b < blocks; ++b)
                    if (!memcmp(next, all + (size_t)b * n, (size_t)n * 8)) repeated = 1;
                if (repeated) break;
            }
            ++blocks;
        }
        uint64_t columns = (uint64_t)blocks * s->width;
        uint64_t cost = 4 * (columns + s->dep_count) * (columns + s->dep_count) * (1 + (s->original.n + 63) / 64);
        if (lanczos_charge(s, cost, 0, 0, 0, 0, 0, cost)) return s->error;
        if (lanczos_correct(s, all, (size_t)blocks * n, blocks, s->opt.correction_space,
                       corrected, (size_t)320 * words, &count)) return s->error;
        memcpy(merged + (size_t)merged_count * words, corrected, (size_t)count * words * 8);
        merged_count += count;
    } else {
        for (unsigned k = 0; ; ++k) {
            if (lanczos_correct(s, all + (size_t)k * n, n, 1, s->opt.correction_space,
                           corrected, (size_t)320 * words, &count)) return s->error;
            memcpy(merged + (size_t)merged_count * words, corrected, (size_t)count * words * 8);
            merged_count += count;
            if (lanczos_independent(s, merged, merged_count, words, merged, &merged_count)) return s->error;
            if (!s->terminal || k == s->opt.recovery_steps || merged_count >= s->target) break;
            if (recovery_power(s, all + (size_t)k * n, all + (size_t)(k + 1) * n)) return s->error;
            ++powers;
            if (!nonzero(all + (size_t)(k + 1) * n, n)) break;
        }
    }
    if (lanczos_independent(s, merged, merged_count, words, merged, &merged_count)) return s->error;
    if (lanczos_poll(s)) return s->error;
    lanczos_history h = {s->history_count, s->iteration, s->rank_sum, s->rng_position,
                    s->terminal, merged_count - s->dep_count, powers, blocks, repeated};
    /* The transaction publishes all state only after the final cancellation
     * observation. Retry retains charges and starts from the old terminal V. */
    s->history[s->history_count++] = h;
    s->dep_count = merged_count < s->target ? merged_count : s->target;
    memcpy(s->dependencies, merged, (size_t)s->dep_count * words * 8);
    memset(s->vectors, 0, (size_t)2 * n * 8);
    s->phase = s->dep_count >= s->target ? DONE : INIT;
    if (s->phase == DONE) s->status = DEPENDENCIES;
    return LANCZOS_OK;
}
