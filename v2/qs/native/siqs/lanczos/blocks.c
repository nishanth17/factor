#include "internal.h"

static unsigned table_bits(unsigned kernel) {
    return kernel == 1 ? 4 : kernel == 2 ? 5 : kernel == 3 ? 6 : kernel == 4 ? 8 : 0;
}
static unsigned slots_for(unsigned width, unsigned bits) {
    unsigned slots = 0;
    for (unsigned start = 0; start < width; start += bits) {
        unsigned k = width - start < bits ? width - start : bits;
        slots += 1u << k;
    }
    return slots;
}
static int check_words(const uint64_t *a, size_t n, unsigned width) {
    if (!width || width > 64 || (n && !a)) return 0;
    uint64_t mask = lanczos_mask(width);
    for (size_t i = 0; i < n; ++i) if (a[i] & ~mask) return 0;
    return 1;
}
/* Small GF(2) right products can tabulate row combinations using the
 * Method of Four Russians. One lookup per input bit group replaces
 * several conditional XOR operations. */
int lanczos_right(lanczos_context *s, const uint64_t *a, size_t n, const uint64_t *b,
             uint32_t width, uint32_t output_width, uint32_t kernel, uint64_t *out) {
    if (!s || n > 100001 || kernel > 4 || (n && !out)
        || !check_words(a, n, width) || !check_words(b, width, output_width))
        return s ? (s->error = LANCZOS_INVALID) : LANCZOS_INVALID;
    unsigned bits = table_bits(kernel), slots = bits ? slots_for(width, bits) : 0;
    uint64_t cost = bits ? 8 * (slots + n * ((width + bits - 1) / bits) + width) : n * width;
    if (lanczos_charge(s, cost, 0, cost, 0, 0, 0, 0)) return s->error;
    ++s->proof[2];
    uint64_t table[2048];
    unsigned offset[16], sizes[16], groups = 0;
    if (bits) {
        unsigned at = 0;
        for (unsigned start = 0; start < width; start += bits) {
            if (lanczos_poll(s)) return s->error;
            unsigned k = width - start < bits ? width - start : bits;
            offset[groups] = at; sizes[groups++] = k;
            table[at] = 0;
            for (unsigned mask = 1; mask < (1u << k); ++mask) {
                unsigned bit = (unsigned)__builtin_ctz(mask);
                table[at + mask] = table[at + (mask & (mask - 1))] ^ b[start + bit];
            }
            at += 1u << k;
        }
    }
    for (size_t i = 0; i < n; ++i) {
        if (!(i % 128) && lanczos_poll(s)) return s->error;
        uint64_t value = 0;
        if (!bits) {
            uint64_t word = a[i];
            while (word) { value ^= b[__builtin_ctzll(word)]; word &= word - 1; }
        } else {
            for (unsigned j = 0, start = 0; j < groups; start += sizes[j++])
                value ^= table[offset[j] + ((a[i] >> start) & lanczos_mask(sizes[j]))];
        }
        out[i] = value;
    }
    return lanczos_poll(s);
}
static void transpose_tile(const uint64_t *a, size_t count, unsigned width,
                            unsigned butterfly, uint32_t *out) {
    memset(out, 0, width * sizeof(uint32_t));
    if (!butterfly) {
        for (size_t i = 0; i < count; ++i)
            for (unsigned j = 0; j < width; ++j)
                if ((a[i] >> j) & 1) out[j] |= UINT32_C(1) << i;
        return;
    }
    const uint32_t masks[] = {0x55555555u, 0x33333333u, 0x0f0f0f0fu, 0x00ff00ffu, 0x0000ffffu};
    for (unsigned first = 0; first < width; first += 32) {
        uint32_t words[32] = {0};
        for (size_t i = 0; i < count; ++i) words[i] = (uint32_t)(a[i] >> first);
        for (unsigned level = 0, shift = 1; level < 5; ++level, shift *= 2) {
            uint32_t mask = masks[level], other = ~mask;
            for (unsigned i = 0; i < 32; ++i) if (!(i & shift)) {
                uint32_t x = words[i], y = words[i + shift];
                words[i] = (x & mask) | ((y & mask) << shift);
                words[i + shift] = ((x & other) >> shift) | (y & other);
            }
        }
        for (unsigned j = 0; j < 32 && first + j < width; ++j) out[first + j] = words[j];
    }
}
int lanczos_inner(lanczos_context *s, const uint64_t *a, const uint64_t *b, size_t n,
             uint32_t width, uint32_t right_width, uint32_t kernel,
             uint32_t fold, uint32_t transpose, uint64_t *out) {
    if (!s || !out || n > 100001 || kernel > 5 || fold > 1 || transpose > 1
        || (fold && (!kernel || kernel == 5)) || (transpose && kernel != 5)
        || !check_words(a, n, width) || !check_words(b, n, right_width))
        return s ? (s->error = LANCZOS_INVALID) : LANCZOS_INVALID;
    unsigned bits = table_bits(kernel), slots = bits ? slots_for(width, bits) : 0;
    uint64_t cost = n * width;
    if (bits) cost = 8 * (slots * bits + n * ((width + bits - 1) / bits) + width);
    if (kernel == 5) {
        cost = 8 * (n * (width + right_width) + ((n + 31) / 32) * width * right_width);
        if (transpose) cost = 8 * ((n + 31) / 32) *
            (1024 * ((width + 31) / 32 + (right_width + 31) / 32) + width * right_width);
    }
    if (lanczos_charge(s, cost, 0, cost, 0, 0, 0, 0)) return s->error;
    ++s->proof[3];
    memset(out, 0, width * 8);
    if (!kernel) {
        for (size_t i = 0; i < n; ++i) {
            if (!(i % 128) && lanczos_poll(s)) return s->error;
            uint64_t word = a[i];
            while (word) { out[__builtin_ctzll(word)] ^= b[i]; word &= word - 1; }
        }
    } else if (bits) {
        uint64_t buckets[2048] = {0};
        unsigned offset[16], sizes[16], groups = 0, at = 0;
        for (unsigned start = 0; start < width; start += bits) {
            unsigned k = width - start < bits ? width - start : bits;
            offset[groups] = at; sizes[groups++] = k; at += 1u << k;
        }
        for (size_t i = 0; i < n; ++i) {
            if (!(i % 128) && lanczos_poll(s)) return s->error;
            for (unsigned j = 0, start = 0; j < groups; start += sizes[j++])
                buckets[offset[j] + ((a[i] >> start) & lanczos_mask(sizes[j]))] ^= b[i];
        }
        for (unsigned j = 0, start = 0; j < groups; start += sizes[j++]) {
            if (lanczos_poll(s)) return s->error;
            uint64_t *table = buckets + offset[j];
            if (fold) {
                for (int lane = (int)sizes[j] - 1; lane >= 0; --lane) {
                    unsigned half = 1u << lane;
                    for (unsigned i = half; i < 2 * half; ++i) out[start + lane] ^= table[i];
                    for (unsigned i = 1; i < half; ++i) table[i] ^= table[half + i];
                }
            } else {
                for (unsigned i = 1; i < (1u << sizes[j]); ++i) {
                    unsigned word = i;
                    while (word) { out[start + __builtin_ctz(word)] ^= table[i]; word &= word - 1; }
                }
            }
        }
    } else {
        for (size_t start = 0; start < n; start += 32) {
            if (lanczos_poll(s)) return s->error;
            uint32_t left[64], right[64];
            size_t count = n - start < 32 ? n - start : 32;
            transpose_tile(a + start, count, width, transpose, left);
            transpose_tile(b + start, count, right_width, transpose, right);
            for (unsigned i = 0; i < width; ++i)
                for (unsigned j = 0; j < right_width; ++j)
                    if (__builtin_parity(left[i] & right[j])) out[i] ^= UINT64_C(1) << j;
        }
    }
    return lanczos_poll(s);
}
int lanczos_inverse(lanczos_context *s, const uint64_t *gram, uint32_t width,
               uint32_t compact, uint64_t *diagonal, uint64_t *out, uint32_t *rank) {
    if (!s || !diagonal || !out || !rank || compact > 1 || !check_words(gram, width, width))
        return s ? (s->error = LANCZOS_INVALID) : LANCZOS_INVALID;
    if (lanczos_charge(s, 8 * (uint64_t)width * width * width, 0,
                  8 * (uint64_t)width * width * width, 0, 0, 0, 0)) return s->error;
    ++s->proof[4];
    uint64_t pivots[64] = {0}, reduced[64] = {0}, inverse[64] = {0};
    uint32_t selected[64], count = 0;
    for (unsigned i = 0; i < width; ++i)
        for (unsigned j = 0; j < width; ++j)
            if (((gram[i] >> j) & 1) != ((gram[j] >> i) & 1)) return s->error = LANCZOS_INVARIANT;
    for (unsigned i = 0; i < width; ++i) {
        if (lanczos_poll(s)) return s->error;
        uint64_t row = gram[i];
        while (row) {
            unsigned bit = 63u - (unsigned)__builtin_clzll(row);
            if (!pivots[bit]) { pivots[bit] = row; selected[count++] = i; break; }
            row ^= pivots[bit];
        }
    }
    uint64_t diag = 0, principal[64] = {0};
    memset(out, 0, width * 8);
    for (unsigned i = 0; i < count; ++i) {
        diag |= UINT64_C(1) << selected[i];
        for (unsigned j = 0; j < count; ++j)
            reduced[i] |= ((gram[selected[i]] >> selected[j]) & 1) << j;
        inverse[i] = UINT64_C(1) << i; principal[i] = reduced[i];
    }
    for (unsigned col = 0; col < count; ++col) {
        if (lanczos_poll(s)) return s->error;
        unsigned pivot = col;
        while (pivot < count && !((reduced[pivot] >> col) & 1)) ++pivot;
        if (pivot == count) return s->error = LANCZOS_INVARIANT;
        uint64_t v = reduced[col]; reduced[col] = reduced[pivot]; reduced[pivot] = v;
        v = inverse[col]; inverse[col] = inverse[pivot]; inverse[pivot] = v;
        for (unsigned row = 0; row < count; ++row) if (row != col && ((reduced[row] >> col) & 1)) {
            reduced[row] ^= reduced[col]; inverse[row] ^= inverse[col];
        }
    }
    for (unsigned i = 0; i < count; ++i)
        for (unsigned j = 0; j < count; ++j)
            out[selected[i]] |= ((inverse[i] >> j) & 1) << selected[j];
    uint64_t product[64], expected[64] = {0}, padded[64] = {0};
    unsigned verify_width = compact ? count : width;
    if (verify_width) {
        for (unsigned i = 0; i < verify_width; ++i) {
            expected[i] = compact ? UINT64_C(1) << i : ((diag >> i) & 1 ? UINT64_C(1) << i : 0);
            padded[i] = (diag >> i) & 1 ? gram[i] & diag : 0;
        }
        const uint64_t *x = compact ? principal : padded, *y = compact ? inverse : out;
        if (lanczos_right(s, x, verify_width, y, verify_width, verify_width, 0, product)) return s->error;
        if (memcmp(product, expected, verify_width * 8)) return s->error = LANCZOS_INVARIANT;
        if (lanczos_right(s, y, verify_width, x, verify_width, verify_width, 0, product)) return s->error;
        if (memcmp(product, expected, verify_width * 8)) return s->error = LANCZOS_INVARIANT;
    }
    *rank = count; *diagonal = diag;
    return LANCZOS_OK;
}

int lanczos_fused(lanczos_context *s, const uint64_t *av, const uint64_t *c,
              const uint64_t *gd, const uint64_t *inverse, uint64_t diagonal,
              uint64_t *vn, uint64_t *pn) {
    unsigned n = s->working.n, width = s->width;
    unsigned bits = table_bits(s->opt.right_kernel);
    unsigned slots = bits ? slots_for(width, bits) : 0;
    uint64_t cost = bits ? 8 * (slots + (uint64_t)n * ((width + bits - 1) / bits) + width) : (uint64_t)n * width;
    if (lanczos_charge(s, 3 * cost + 8 * (uint64_t)n, 0, 3 * cost, 0, 0, 0, 0)) return s->error;
    s->proof[2] += 3;
    uint64_t tables[3][2048];
    const uint64_t *matrices[3] = {c, gd, inverse};
    unsigned offset[16], sizes[16], groups = 0;
    if (bits) {
        unsigned at = 0;
        for (unsigned start = 0; start < width; start += bits) {
            if (lanczos_poll(s)) return s->error;
            unsigned k = width - start < bits ? width - start : bits;
            offset[groups] = at; sizes[groups++] = k;
            for (unsigned m = 0; m < 3; ++m) {
                tables[m][at] = 0;
                for (unsigned mask = 1; mask < (1u << k); ++mask)
                    tables[m][at + mask] = tables[m][at + (mask & (mask - 1))]
                        ^ matrices[m][start + __builtin_ctz(mask)];
            }
            at += 1u << k;
        }
    }
    uint64_t complement = lanczos_mask(width) ^ diagonal;
    for (unsigned i = 0; i < n; ++i) {
        if (!(i % 128) && lanczos_poll(s)) return s->error;
        uint64_t v = s->vectors[i], p = s->vectors[n + i], vc = 0, pgd = 0, ve = 0;
        if (!bits) {
            uint64_t word = v;
            while (word) { unsigned j = __builtin_ctzll(word); vc ^= c[j]; ve ^= inverse[j]; word &= word - 1; }
            word = p;
            while (word) { pgd ^= gd[__builtin_ctzll(word)]; word &= word - 1; }
        } else {
            for (unsigned j = 0, start = 0; j < groups; start += sizes[j++]) {
                unsigned vi = (unsigned)((v >> start) & lanczos_mask(sizes[j]));
                unsigned pi = (unsigned)((p >> start) & lanczos_mask(sizes[j]));
                vc ^= tables[0][offset[j] + vi]; pgd ^= tables[1][offset[j] + pi]; ve ^= tables[2][offset[j] + vi];
            }
        }
        vn[i] = (av[i] & diagonal) ^ (v & complement) ^ vc ^ pgd;
        pn[i] = ve ^ (p & complement);
    }
    return lanczos_poll(s);
}
