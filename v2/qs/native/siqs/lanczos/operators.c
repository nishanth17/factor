#include "internal.h"

static uint64_t load_word(const unsigned char *p) {
    uint64_t value = 0;
    for (unsigned i = 0; i < 8; ++i) value |= (uint64_t)p[i] << (8 * i);
    return value;
}
int d1_sparse_build(d1_context *s, d1_sparse *a, uint32_t m, uint32_t n,
                    const unsigned char *data, size_t bytes) {
    if (m > 100001 || n > 65536) return s->error = D1_INVALID;
    size_t words = (m + 63u) / 64u;
    if (bytes != (size_t)n * words * 8 || (bytes && !data))
        return s->error = D1_INVALID;
    if (d1_charge(s, 130 * (uint64_t)n * words, 0, 0, 0, 0, 0, 0)) return s->error;
    a->m = m; a->n = n;
    a->offsets = d1_allocate(s, (size_t)n + 1, sizeof(uint64_t));
    if (!a->offsets) return s->error;
    uint64_t nnz = 0;
    for (uint32_t j = 0; j < n; ++j) {
        if (!(j % 128) && d1_poll(s)) return s->error;
        for (size_t k = 0; k < words; ++k) {
            if (!(k % 1024) && d1_poll(s)) return s->error;
            uint64_t v = load_word(data + ((size_t)j * words + k) * 8);
            if (k + 1 == words && m % 64 && v & ~d1_mask(m % 64))
                return s->error = D1_INVALID;
            nnz += (unsigned)__builtin_popcountll(v);
        }
        a->offsets[j + 1] = nnz;
    }
    a->nnz = nnz;
    a->indices = d1_allocate(s, nnz, sizeof(uint32_t));
    if (!a->indices) return s->error;
    uint64_t pos = 0;
    for (uint32_t j = 0; j < n; ++j) {
        if (!(j % 128) && d1_poll(s)) return s->error;
        for (size_t k = 0; k < words; ++k) {
            if (!(k % 1024) && d1_poll(s)) return s->error;
            uint64_t value = load_word(data + ((size_t)j * words + k) * 8);
            while (value) {
                a->indices[pos++] = (uint32_t)(64 * k + __builtin_ctzll(value));
                value &= value - 1;
            }
        }
    }
    return D1_OK;
}
int d1_layout(d1_context *s) {
    d1_sparse *a = &s->working;
    if (!s->opt.layout) return D1_OK;
    a->row_offsets = d1_allocate(s, (size_t)a->m + 1, sizeof(uint64_t));
    a->columns = d1_allocate(s, a->nnz, sizeof(uint32_t));
    if (!a->row_offsets || !a->columns) return s->error;
    for (uint64_t k = 0; k < a->nnz; ++k) {
        if (!(k % 1024) && d1_poll(s)) return s->error;
        ++a->row_offsets[a->indices[k] + 1];
    }
    if (s->opt.layout == 2) {
        /* Select by descending degree, ties by original constraint index,
         * then sort the selected rows into canonical constraint order. */
        for (uint32_t k = 0; k < s->opt.heavy_rows; ++k) {
            uint32_t best = UINT32_MAX;
            uint64_t degree = 0;
            for (uint32_t r = 0; r < a->m; ++r) {
                if (!(r % 1024) && d1_poll(s)) return s->error;
                int seen = 0;
                for (uint32_t i = 0; i < a->heavy_count; ++i)
                    if (a->heavy[i] == r) seen = 1;
                if (!seen && a->row_offsets[r + 1] > degree) {
                    best = r; degree = a->row_offsets[r + 1];
                }
            }
            if (best == UINT32_MAX) break;
            a->heavy[a->heavy_count++] = best;
        }
        for (uint32_t i = 1; i < a->heavy_count; ++i) {
            uint32_t value = a->heavy[i], j = i;
            while (j && a->heavy[j - 1] > value) {
                a->heavy[j] = a->heavy[j - 1]; --j;
            }
            a->heavy[j] = value;
        }
        a->heavy_masks = d1_allocate(s, a->n, sizeof(uint64_t));
        a->heavy_lane = d1_allocate(s, a->m, 1);
        a->light_offsets = d1_allocate(s, (size_t)a->n + 1, 8);
        a->light_indices = d1_allocate(s, a->nnz, sizeof(uint32_t));
        for (unsigned h = 0; h < a->heavy_count && a->heavy_lane; ++h) a->heavy_lane[a->heavy[h]] = (unsigned char)(h + 1);
        if (!a->heavy_masks || !a->heavy_lane || !a->light_offsets || !a->light_indices) return s->error;
    }
    for (uint32_t k = 0; k < a->heavy_count; ++k) a->row_offsets[a->heavy[k] + 1] = 0;
    for (uint32_t r = 0; r < a->m; ++r) a->row_offsets[r + 1] += a->row_offsets[r];
    /* Temporary cursors are represented by the next-row positions in columns
     * construction; a separate bounded array avoids changing immutable offsets. */
    uint64_t *cursor = d1_allocate(s, (size_t)a->m + 1, sizeof(uint64_t));
    if (!cursor) return s->error = D1_ALLOC;
    memcpy(cursor, a->row_offsets, ((size_t)a->m + 1) * sizeof(uint64_t));
    uint64_t light = 0;
    for (uint32_t j = 0; j < a->n && !s->error; ++j) {
        if (!(j % 128) && d1_poll(s)) break;
        for (uint64_t k = a->offsets[j]; k < a->offsets[j + 1]; ++k) {
            uint32_t r = a->indices[k];
            unsigned h = a->heavy_lane ? a->heavy_lane[r] : 0;
            if (h) a->heavy_masks[j] |= UINT64_C(1) << (h - 1);
            else {
                a->columns[cursor[r]++] = j;
                if (a->light_indices) a->light_indices[light++] = r;
            }
        }
        if (a->light_offsets) a->light_offsets[j + 1] = light;
    }
    d1_release(s, cursor, ((size_t)a->m + 1) * 8);
    return s->error;
}
/* Apply the relation matrix or its transpose by XORing packed vectors
 * at the nonzero entries. Dense heavy rows can use a separate kernel
 * while other rows remain sparse. */
int d1_apply(d1_context *s, const d1_sparse *a, int transpose,
             const uint64_t *input, uint32_t width, uint64_t *out, int layout) {
    if (d1_charge(s, 2 * (a->nnz + a->m + a->n), 1, 0, 0, 0, 0, 0))
        return s->error;
    ++s->proof[transpose ? 1 : 0];
    size_t output_count = transpose ? a->n : a->m;
    if (output_count) memset(out, 0, output_count * 8);
    if (layout && a->row_offsets && !transpose) {
        for (uint32_t r = 0; r < a->m; ++r) {
            if (!(r % 128) && d1_poll(s)) return s->error;
            uint64_t value = 0;
            for (uint64_t k = a->row_offsets[r]; k < a->row_offsets[r + 1]; ++k) {
                if (!(k % 1024) && d1_poll(s)) return s->error;
                value ^= input[a->columns[k]];
            }
            out[r] = value;
        }
    } else {
        const uint64_t *offsets = layout && a->light_offsets ? a->light_offsets : a->offsets;
        const uint32_t *indices = layout && a->light_indices ? a->light_indices : a->indices;
        for (uint32_t j = 0; j < a->n; ++j) {
            if (!(j % 128) && d1_poll(s)) return s->error;
            uint64_t value = transpose ? 0 : input[j];
            for (uint64_t k = offsets[j]; k < offsets[j + 1]; ++k) {
                if (!(k % 1024) && d1_poll(s)) return s->error;
                uint32_t r = indices[k];
                if (transpose) value ^= input[r];
                else out[r] ^= value;
            }
            if (transpose) out[j] = value;
        }
    }
    if (layout && a->heavy_count) {
        uint64_t dense[64] = {0};
        unsigned hwidth = s->opt.heavy_kernel ? a->heavy_count : 64;
        unsigned owidth = s->opt.heavy_kernel ? width : 64;
        if (!transpose) {
            if (d1_inner(s, a->heavy_masks, input, a->n, hwidth, owidth,
                         s->opt.inner_kernel, s->opt.bucket_fold,
                         s->opt.transpose_mode, dense)) return s->error;
            for (unsigned h = 0; h < a->heavy_count; ++h) out[a->heavy[h]] = dense[h];
        } else {
            for (unsigned h = 0; h < a->heavy_count; ++h) dense[h] = input[a->heavy[h]];
            /* Reuse a retained coordinate scratch slot, never an output alias. */
            uint64_t *extra = s->row_scratch;
            if (d1_right(s, a->heavy_masks, a->n, dense, hwidth, owidth,
                         s->opt.right_kernel, extra)) return s->error;
            for (unsigned j = 0; j < a->n; ++j) out[j] ^= extra[j];
        }
    }
    return d1_poll(s);
}
int d1_lift(d1_context *s, const uint64_t *block, uint32_t width, uint64_t *out) {
    if (s->identity_lift) {
        if (d1_charge(s, s->working.n, 0, 0, 0, 0, 0, 0)) return s->error;
        if (s->working.n) memcpy(out, block, (size_t)s->working.n * 8);
        return D1_OK;
    }
    return d1_apply(s, &s->lift, 0, block, width, out, 0);
}
int d1_product(d1_context *s, uint32_t id, uint32_t transpose,
               const uint64_t *input, size_t count, uint32_t width,
               uint64_t *output, size_t output_count) {
    if (!s || id > 2 || transpose > 1 || !width || width > 64) return D1_INVALID;
    s->error = 0;
    if (id == 2 && s->identity_lift) {
        if (count != s->working.n || output_count != count || (count && (!input || !output))) return D1_INVALID;
        uint64_t mask = d1_mask(width);
        for (size_t i = 0; i < count; ++i) if (input[i] & ~mask) return D1_INVALID;
        return d1_lift(s, input, width, output);
    }
    const d1_sparse *a = id == 0 ? &s->original : id == 1 ? &s->working : &s->lift;
    if (count != (transpose ? a->m : a->n) || output_count != (transpose ? a->n : a->m)
        || (count && !input) || (output_count && !output)) return D1_INVALID;
    uint64_t mask = d1_mask(width);
    for (size_t i = 0; i < count; ++i) if (input[i] & ~mask) return D1_INVALID;
    return d1_apply(s, a, transpose, input, width, output, id == 1);
}
int d1_coordinates(uint32_t rows, uint32_t cols, const uint32_t *pairs,
                    size_t count, unsigned char *out, size_t bytes) {
    if (rows > 100001 || cols > 65536 || count > SIZE_MAX / (2 * sizeof(uint32_t)))
        return D1_INVALID;
    size_t stride = (size_t)((rows + 63u) / 64u) * 8;
    if (bytes != stride * cols || (bytes && !out) || (count && !pairs)) return D1_INVALID;
    if (bytes) memset(out, 0, bytes);
    for (size_t i = 0; i < count; ++i) {
        uint32_t row = pairs[2 * i], col = pairs[2 * i + 1];
        if (row >= rows || col >= cols) return D1_INVALID;
        out[(size_t)col * stride + row / 8] ^= (unsigned char)(1u << (row % 8));
    }
    return D1_OK;
}
