#ifndef FACTOR_NATIVE_SIQS_ATOM_STORAGE_H
#define FACTOR_NATIVE_SIQS_ATOM_STORAGE_H
#include <stdlib.h>
#include <string.h>

#ifndef NQS_ATOM_ALLOC
#define NQS_ATOM_ALLOC malloc
#endif

static inline nqs_factor atom_factor_at(const nqs_atom *atom, uint32_t index) {
#if NQS_COMPACT_ATOM_STORAGE
    if (atom->compact_factors) {
        uint32_t word = ((const uint32_t *)atom->factors)[index];
        return (nqs_factor){word >> 16, word & UINT16_MAX};
    }
#endif
    return atom->factors[index];
}

#if NQS_COMPACT_ATOM_STORAGE
static int packed_factor_order(const void *left, const void *right) {
    uint32_t a = *(const uint32_t *)left, b = *(const uint32_t *)right;
    return (a > b) - (a < b);
}

/* Each published candidate has distinct coalesced factor indices. Packing
 * index in the high half preserves their index sort order. Check both fields
 * once before allocation; unsupported powers retain the exact wide format. */
static inline nqs_factor *copy_atom_factors(const nqs_factor *from, uint32_t count,
                                       uint16_t *compact) {
    if (count > UINT16_MAX) return NULL;
    uint32_t packed = 1;
    for (uint32_t i = 0; i < count; ++i)
        if (from[i].index > UINT16_MAX || from[i].exponent > UINT16_MAX) {
            packed = 0;
            break;
        }
    size_t size = packed ? sizeof(uint32_t) : sizeof(nqs_factor);
    void *memory = NQS_ATOM_ALLOC((size_t)(count ? count : 1) * size);
    if (!memory) return NULL;
    if (packed) {
        uint32_t *words = memory;
        for (uint32_t i = 0; i < count; ++i)
            words[i] = (from[i].index << 16) | from[i].exponent;
        qsort(words, count, sizeof(uint32_t), packed_factor_order);
    } else {
        memcpy(memory, from, (size_t)count * sizeof(nqs_factor));
        /* The caller retains the original wide comparator and sort. */
    }
    *compact = packed;
    return memory;
}

/* Mixed-format short cycles return the unchanged wide public row format.
 * Count/check first, then allocate exactly once. No transient decoded lists
 * are retained or allocated. Atom storage is immutable under the mutex. */
static inline nqs_factor *merge_atom_factors(
    const nqs_atom *a, const nqs_atom *b, uint32_t *count, int *overflow) {
    uint32_t na = a->count, nb = b ? b->count : 0;
    uint32_t i = 0, j = 0, n = 0;
    *overflow = 0;
    while (i < na && j < nb) {
        nqs_factor x = atom_factor_at(a, i), y = atom_factor_at(b, j);
        if (x.index < y.index) ++i;
        else if (y.index < x.index) ++j;
        else {
            if (x.exponent > UINT32_MAX - y.exponent) {
                *overflow = 1;
                return NULL;
            }
            ++i;
            ++j;
        }
        ++n;
    }
    n += na - i + nb - j;
    nqs_factor *out = NQS_ATOM_ALLOC((size_t)(n ? n : 1) * sizeof(nqs_factor));
    if (!out) return NULL;
    i = j = 0;
    uint32_t next = 0;
    while (i < na && j < nb) {
        nqs_factor x = atom_factor_at(a, i), y = atom_factor_at(b, j);
        if (x.index < y.index) { out[next++] = x; ++i; }
        else if (y.index < x.index) { out[next++] = y; ++j; }
        else {
            out[next++] = (nqs_factor){x.index, x.exponent + y.exponent};
            ++i;
            ++j;
        }
    }
    while (i < na) out[next++] = atom_factor_at(a, i++);
    while (j < nb) out[next++] = atom_factor_at(b, j++);
    *count = n;
    return out;
}
#endif
#endif
