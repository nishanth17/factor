#include <stdlib.h>
static _Thread_local long failure_after = -1;
static void *test_atom_malloc(size_t bytes) {
    if (!failure_after) return NULL;
    if (failure_after > 0) --failure_after;
    return malloc(bytes);
}
#define NQS_ATOM_ALLOC test_atom_malloc
#include "../../qs/native/siqs/internal.h"

int nqs_test_atom_copy(const nqs_factor *input, uint32_t count, uint32_t base_count,
                   nqs_factor *output, uint64_t *facts, uint32_t fail) {
    if ((!input && count) || !output || !facts || count > 60000
        || base_count < 1 || base_count > 60000 || fail > 1) return 0;
    for (uint32_t i = 0; i < count; ++i) {
        if (input[i].index >= base_count || !input[i].exponent) return 0;
        for (uint32_t j = 0; j < i; ++j)
            if (input[j].index == input[i].index) return 0;
    }
    nqs_atom atom = {.count = count};
    uint16_t compact = 99;
    failure_after = fail ? 0 : -1;
    atom.factors = copy_atom_factors(input, count, &compact);
    failure_after = -1;
    if (!atom.factors) return compact == 99 ? 2 : 0;
    atom.compact_factors = compact;
    if (!compact) {
        /* The normal caller keeps its original wide comparator. */
        for (uint32_t i = 1; i < count; ++i) {
            nqs_factor value = atom.factors[i];
            uint32_t j = i;
            while (j && atom.factors[j - 1].index > value.index) {
                atom.factors[j] = atom.factors[j - 1];
                --j;
            }
            atom.factors[j] = value;
        }
    }
    for (uint32_t i = 0; i < count; ++i) output[i] = atom_factor_at(&atom, i);
    facts[0] = compact;
    facts[1] = (uint64_t)(count ? count : 1) * (compact ? 4 : 8);
    facts[2] = sizeof(nqs_atom);
    free(atom.factors);
    return 1;
}

int nqs_test_atom_merge(const nqs_factor *a, uint32_t na,
                         const nqs_factor *b, uint32_t nb, uint32_t force_wide,
                         uint32_t fail, nqs_factor *output, uint32_t capacity,
                         uint64_t *facts) {
    if ((!a && na) || (!b && nb) || !output || !facts || na > 60000
        || nb > 60000 || force_wide > 3 || fail > 1) return 0;
    const nqs_factor *inputs[2] = {a, b};
    uint32_t counts[2] = {na, nb};
    for (uint32_t side = 0; side < 2; ++side)
        for (uint32_t i = 0; i < counts[side]; ++i)
            if (inputs[side][i].index >= 60000 || !inputs[side][i].exponent
                || (i && inputs[side][i - 1].index >= inputs[side][i].index))
                return 0;
    nqs_atom first = {.count = na}, second = {.count = nb};
    failure_after = -1;
    first.factors = copy_atom_factors(a, na, &first.compact_factors);
    second.factors = copy_atom_factors(b, nb, &second.compact_factors);
    if (!first.factors || !second.factors) goto failed;
    if (force_wide & 1) {
        free(first.factors);
        first.factors = malloc((size_t)(na ? na : 1) * sizeof(nqs_factor));
        if (!first.factors) goto failed;
        memcpy(first.factors, a, (size_t)na * sizeof(nqs_factor));
        first.compact_factors = 0;
    }
    if (force_wide & 2) {
        free(second.factors);
        second.factors = malloc((size_t)(nb ? nb : 1) * sizeof(nqs_factor));
        if (!second.factors) goto failed;
        memcpy(second.factors, b, (size_t)nb * sizeof(nqs_factor));
        second.compact_factors = 0;
    }
    uint32_t count = 0xfeed;
    int overflow;
    failure_after = fail ? 0 : -1;
    nqs_factor *merged = merge_atom_factors(&first, &second, &count, &overflow);
    failure_after = -1;
    if (!merged) {
        free(first.factors);
        free(second.factors);
        return count == 0xfeed ? (overflow ? 3 : 2) : 0;
    }
    if (count > capacity) { free(merged); goto failed; }
    if (count) memcpy(output, merged, (size_t)count * sizeof(nqs_factor));
    facts[0] = count;
    facts[1] = first.compact_factors;
    facts[2] = second.compact_factors;
    free(merged);
    free(first.factors);
    free(second.factors);
    return 1;
failed:
    failure_after = -1;
    free(first.factors);
    free(second.factors);
    return 0;
}

/* Called only on a joined owner. This walk observes actual retained storage
 * and never runs in a clean collection interval. */
int nqs_test_atom_inventory(nqs_context *ctx, uint64_t *out, uint32_t length) {
    if (!ctx || !out || length != 8
        || !atomic_load_explicit(&ctx->finished, memory_order_acquire)) return 0;
    memset(out, 0, 8 * sizeof(uint64_t));
    out[0] = ctx->atom_count;
    out[1] = ctx->atom_capacity;
    out[2] = sizeof(nqs_atom);
    for (uint32_t i = 0; i < ctx->atom_count; ++i) {
        nqs_atom *atom = ctx->atoms + i;
        out[3] += atom->compact_factors != 0;
        out[4] += atom->compact_factors == 0;
        out[5] += atom->count;
        out[6] += (uint64_t)atom->count * (atom->compact_factors ? 4 : 8);
        for (uint32_t k = 0; k < atom->count; ++k) {
            nqs_factor factor = atom_factor_at(atom, k);
            if (factor.index >= ctx->base.count || !factor.exponent) return 0;
            if (factor.exponent > out[7]) out[7] = factor.exponent;
        }
    }
    return 1;
}
