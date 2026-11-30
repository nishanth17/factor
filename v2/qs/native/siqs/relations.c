#include "internal.h"
#include <stdlib.h>
#include <string.h>
#if NQS_SHORT_CYCLE_TRACE
#include <stdio.h>
#endif

#if NQS_PACKED_ATOMS
/* Each atomic relation's canonical limbs and factor list are immutable
 * until graph teardown. Keep their addresses stable even when the atom
 * index array grows. The publisher fills this arena under ctx->mutex. */
struct nqs_atom_slab {
    nqs_atom_slab *previous;
    size_t used;
};
#define NQS_ATOM_SLAB_BYTES (64U * 1024U)

_Static_assert(sizeof(nqs_atom_slab) % _Alignof(nqs_factor) == 0
               && sizeof(nqs_atom_slab) % _Alignof(mp_limb_t) == 0
               && sizeof(nqs_factor) % _Alignof(mp_limb_t) == 0
               && sizeof(mp_limb_t) % _Alignof(nqs_factor) == 0,
               "atom payloads must preserve both element alignments");

static void *atom_payload(nqs_context *ctx, size_t bytes) {
    const size_t capacity = NQS_ATOM_SLAB_BYTES - sizeof(nqs_atom_slab);
    if (bytes > capacity) return NULL;
    nqs_atom_slab *slab = ctx->atom_slabs;
    if (!slab || bytes > capacity - slab->used) {
        nqs_atom_slab *next = malloc(NQS_ATOM_SLAB_BYTES);
        if (!next) return NULL;
        next->previous = slab;
        next->used = 0;
        ctx->atom_slabs = slab = next;
    }
    void *payload = (unsigned char *)slab + sizeof(*slab) + slab->used;
    slab->used += bytes;
    return payload;
}

/* Reuse the earlier compact-atom encoding and its unsigned index order. */
static inline nqs_factor atom_factor_at(const nqs_atom *atom, uint32_t index) {
    if (atom->compact_factors) {
        uint32_t word = ((const uint32_t *)atom->factors)[index];
        return (nqs_factor){word >> 16, word & UINT16_MAX};
    }
    return ((const nqs_factor *)atom->factors)[index];
}

static int packed_factor_order(const void *left, const void *right) {
    uint32_t a = *(const uint32_t *)left, b = *(const uint32_t *)right;
    return (a > b) - (a < b);
}

#endif

static nqs_factor *short_cycle_factors(const nqs_factor *a, uint32_t na,
                                       const nqs_factor *b, uint32_t nb,
                                       uint32_t *count, int *overflow) {
    *overflow = 0;
    if (!nb) {
        nqs_factor *out = malloc((size_t)(na ? na : 1) * sizeof(nqs_factor));
        if (!out) return NULL;
        if (na) memcpy(out, a, (size_t)na * sizeof(nqs_factor));
        *count = na;
        return out;
    }
    uint32_t i = 0, j = 0, n = 0;
    /* The input lists are immutable under the publication mutex. Count the
     * union and check every sum before allocating or writing its result.
     * Even the diagnostic domain has na,nb<=60000, so counts and byte sizes
     * fit u32 and size_t. Actual published atoms have at most96 factors. */
    while (i < na && j < nb) {
        if (a[i].index < b[j].index) ++i;
        else if (b[j].index < a[i].index) ++j;
        else {
            if (a[i].exponent > UINT32_MAX - b[j].exponent) {
                *overflow = 1;
                return NULL;
            }
            ++i; ++j;
        }
        ++n;
    }
    n += na - i + nb - j;
    nqs_factor *out = malloc((size_t)(n ? n : 1) * sizeof(nqs_factor));
    if (!out) return NULL;
    i = j = 0;
    uint32_t next = 0;
    while (i < na && j < nb) {
        if (a[i].index < b[j].index) out[next++] = a[i++];
        else if (b[j].index < a[i].index) out[next++] = b[j++];
        else {
            /* The first pass proved this sum; neither input can change. */
            out[next++] = (nqs_factor){a[i].index, a[i].exponent + b[j].exponent};
            ++i; ++j;
        }
    }
    while (i < na) out[next++] = a[i++];
    while (j < nb) out[next++] = b[j++];
    *count = n;
    return out;
}

int nqs_debug_short_cycle_merge(const nqs_factor *first, uint32_t first_count,
                                const nqs_factor *second, uint32_t second_count,
                                uint32_t base_count, nqs_factor *output,
                                uint32_t capacity) {
    if (!base_count || base_count > 60000 || first_count > base_count
        || second_count > base_count || (!first && first_count)
        || (!second && second_count) || !output) return -1;
    const nqs_factor *inputs[2] = {first, second};
    uint32_t counts[2] = {first_count, second_count};
    for (uint32_t side = 0; side < 2; ++side)
        for (uint32_t i = 0; i < counts[side]; ++i)
            if (inputs[side][i].index >= base_count || !inputs[side][i].exponent
                || (i && inputs[side][i - 1].index >= inputs[side][i].index))
                return -1;
    uint32_t count = 0;
    int overflow;
    nqs_factor *factors = short_cycle_factors(first, first_count, second,
                                               second_count, &count, &overflow);
    if (!factors) return -1;
    if (count > capacity) { free(factors); return -1; }
    if (count) memcpy(output, factors, (size_t)count * sizeof(nqs_factor));
    free(factors);
    return (int)count;
}

static uint64_t mix(uint64_t z) {
    z ^= z >> 30; z *= UINT64_C(0xbf58476d1ce4e5b9);
    z ^= z >> 27; z *= UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

static int hashes(nqs_context *ctx, uint32_t capacity) {
    uint32_t *atoms = calloc(capacity, sizeof(uint32_t));
    uint32_t *vertices = calloc(capacity, sizeof(uint32_t));
    if (!atoms || !vertices) { free(atoms); free(vertices); return 0; }
    for (uint32_t i = 0; i < ctx->atom_count; ++i) {
        uint32_t slot = (uint32_t)mix(mpz_get_ui(ctx->atoms[i].u)) & (capacity - 1);
        while (atoms[slot]) slot = (slot + 1) & (capacity - 1);
        atoms[slot] = i + 1;
    }
    for (uint32_t i = 0; i < ctx->vertex_count; ++i) {
        uint32_t slot = (uint32_t)mix(ctx->vertices[i].prime) & (capacity - 1);
        while (vertices[slot]) slot = (slot + 1) & (capacity - 1);
        vertices[slot] = i + 1;
    }
    free(ctx->atom_hash); free(ctx->vertex_hash);
    ctx->atom_hash = atoms; ctx->vertex_hash = vertices;
    ctx->hash_capacity = capacity;
    return 1;
}

int nqs_graph_init(nqs_context *ctx) {
    ctx->atom_capacity = ctx->row_capacity = ctx->vertex_capacity = 1024;
    ctx->atoms = malloc(ctx->atom_capacity * sizeof(nqs_atom));
    ctx->rows = malloc(ctx->row_capacity * sizeof(nqs_row));
    ctx->vertices = malloc(ctx->vertex_capacity * sizeof(nqs_vertex));
    ctx->exponents = calloc(ctx->base.count, sizeof(uint32_t));
    /* The spanning forest has at most two vertices per retained atom. A
     * cycle path never repeats an edge and therefore fits this finite bound. */
    ctx->path = malloc((size_t)ctx->config.max_relations * sizeof(uint32_t));
    if (!ctx->atoms || !ctx->rows || !ctx->vertices || !ctx->exponents || !ctx->path)
        return 0;
    ctx->vertices[0] = (nqs_vertex){.prime = 1, .parent = 0, .edge = NQS_NONE,
                                  .component = 0, .size = 1};
    ctx->vertex_count = 1;
    ctx->row_target = ctx->base.count + 1 + ctx->config.row_excess;
    return hashes(ctx, 2048);
}

void nqs_graph_clear(nqs_context *ctx) {
#if NQS_PACKED_ATOMS
    /* The GMP atom views do not own their limbs. Free their common
     * storage once, after all collection threads have joined. */
    while (ctx->atom_slabs) {
        nqs_atom_slab *slab = ctx->atom_slabs;
        ctx->atom_slabs = slab->previous;
        free(slab);
    }
#else
    for (uint32_t i = 0; i < ctx->atom_count; ++i) {
        mpz_clear(ctx->atoms[i].u); free(ctx->atoms[i].factors);
    }
#endif
    for (uint32_t i = 0; i < ctx->row_count; ++i) {
        mpz_clears(ctx->rows[i].u, ctx->rows[i].square, NULL);
        free(ctx->rows[i].factors);
    }
    free(ctx->atoms); free(ctx->rows); free(ctx->vertices);
    free(ctx->atom_hash); free(ctx->vertex_hash); free(ctx->exponents); free(ctx->path);
}

static uint32_t vertex(nqs_context *ctx, uint64_t prime) {
    uint32_t slot = (uint32_t)mix(prime) & (ctx->hash_capacity - 1);
    while (ctx->vertex_hash[slot]) {
        uint32_t i = ctx->vertex_hash[slot] - 1;
        if (ctx->vertices[i].prime == prime) return i;
        slot = (slot + 1) & (ctx->hash_capacity - 1);
    }
    if (ctx->vertex_count == ctx->vertex_capacity) {
        uint32_t capacity = 2 * ctx->vertex_capacity;
        void *p = realloc(ctx->vertices, (size_t)capacity * sizeof(nqs_vertex));
        if (!p) return NQS_NONE;
        ctx->vertices = p; ctx->vertex_capacity = capacity;
    }
    uint32_t i = ctx->vertex_count++;
    ctx->vertices[i] = (nqs_vertex){.prime = prime, .parent = i, .edge = NQS_NONE,
                                  .component = i, .size = 1};
    ctx->vertex_hash[slot] = i + 1;
    return i;
}

/* Union-find answers whether two large primes are already connected.
 * The separate tree edges preserve the original partial relations
 * needed to recover a cycle. */
static uint32_t component(nqs_context *ctx, uint32_t v) {
    uint32_t root = v;
    while (ctx->vertices[root].component != root) root = ctx->vertices[root].component;
    while (ctx->vertices[v].component != v) {
        uint32_t next = ctx->vertices[v].component;
        ctx->vertices[v].component = root;
        v = next;
    }
    return root;
}

static void join(nqs_context *ctx, uint32_t a, uint32_t b, uint32_t edge,
                   uint32_t ca, uint32_t cb) {
    if (ctx->vertices[ca].size > ctx->vertices[cb].size) {
        uint32_t t = a; a = b; b = t; t = ca; ca = cb; cb = t;
    }
    /* Reroot the smaller component's actual spanning tree. DSU path
     * compression is separate and never destroys relation provenance. */
    uint32_t cur = a, previous = NQS_NONE, prior_edge = NQS_NONE;
    for (;;) {
        uint32_t next = ctx->vertices[cur].parent, next_edge = ctx->vertices[cur].edge;
        ctx->vertices[cur].parent = previous == NQS_NONE ? cur : previous;
        ctx->vertices[cur].edge = prior_edge;
        if (next == cur) break;
        previous = cur; prior_edge = next_edge; cur = next;
    }
    ctx->vertices[a].parent = b; ctx->vertices[a].edge = edge;
    ctx->vertices[ca].component = cb;
    ctx->vertices[cb].size += ctx->vertices[ca].size;
}

static int factor_order(const void *a, const void *b) {
    uint32_t x = ((const nqs_factor *)a)->index, y = ((const nqs_factor *)b)->index;
    return x < y ? -1 : x != y;
}

static int verified(nqs_worker *w, const mpz_t u, uint32_t sign,
                      const nqs_factor *factors, uint32_t count,
                      uint64_t lp1, uint64_t lp2, const mpz_t square) {
    mpz_set_ui(w->product, lp1);
    mpz_mul_ui(w->product, w->product, lp2);
    if (square) {
        mpz_mul(w->product, w->product, square);
        mpz_mul(w->product, w->product, square);
    } else if (w->ctx->q2) mpz_mul_ui(w->product, w->product, 4);
    for (uint32_t j = 0; j < count; ++j) {
        mpz_ui_pow_ui(w->power, w->ctx->base.prime[factors[j].index], factors[j].exponent);
        mpz_mul(w->product, w->product, w->power);
        mpz_mod(w->product, w->product, w->ctx->n);
    }
    if (sign) mpz_neg(w->product, w->product);
    mpz_mul(w->check, u, u);
    mpz_sub(w->check, w->check, w->product);
    return mpz_divisible_p(w->check, w->ctx->n);
}

/* In the Lenstra-Manasse double-large-prime method, a new edge that
 * closes a cycle makes every large-prime exponent even. Recover the
 * tree path and carry its square correction into the verified row. */
static int row(nqs_worker *w, uint32_t a, uint32_t b, uint32_t edge) {
    nqs_context *ctx = w->ctx;
    uint64_t stamp = ++ctx->cycle_stamp;
    uint32_t v = a;
    for (;;) {
        ctx->vertices[v].stamp = stamp;
        if (ctx->vertices[v].parent == v) break;
        v = ctx->vertices[v].parent;
    }
    uint32_t common = b;
    while (ctx->vertices[common].stamp != stamp) common = ctx->vertices[common].parent;
    uint32_t count = 0;
    ctx->path[count++] = edge;
    mpz_t u, square;
    mpz_inits(u, square, NULL);
    mpz_set_ui(u, 1); mpz_set_ui(square, ctx->vertices[common].prime);
    for (uint32_t side = 0; side < 2; ++side) {
        v = side ? b : a;
        while (v != common) {
            if (count >= ctx->config.max_relations) goto failed;
            ctx->path[count++] = ctx->vertices[v].edge;
            mpz_mul_ui(square, square, ctx->vertices[v].prime);
            mpz_mod(square, square, ctx->n);
            v = ctx->vertices[v].parent;
        }
    }
    if (ctx->q2) mpz_mul_2exp(square, square, count);
    mpz_mod(square, square, ctx->n);
    const int short_cycle = NQS_SHORT_CYCLE_FACTORS && count <= 2;
    if (!short_cycle)
        memset(ctx->exponents, 0, ctx->base.count * sizeof(uint32_t));
    uint32_t sign = 0, nonzero = 0;
    for (uint32_t j = 0; j < count; ++j) {
        nqs_atom *atom = ctx->atoms + ctx->path[j];
        mpz_mul(u, u, atom->u); mpz_mod(u, u, ctx->n);
        sign ^= atom->sign;
        if (short_cycle) continue;
        for (uint32_t k = 0; k < atom->count; ++k) {
#if NQS_PACKED_ATOMS
            nqs_factor factor = atom_factor_at(atom, k);
            uint32_t index = factor.index, exponent = factor.exponent;
#else
            uint32_t index = atom->factors[k].index, exponent = atom->factors[k].exponent;
#endif
            if (ctx->exponents[index] > UINT32_MAX - exponent) {
                nqs_fail(ctx, "cycle exponent exceeds its exact u32 representation");
                goto failed;
            }
            ctx->exponents[index] += exponent;
        }
    }
    nqs_factor *factors;
    if (short_cycle) {
        const nqs_atom *first = ctx->atoms + ctx->path[0];
        const nqs_atom *second = count == 2 ? ctx->atoms + ctx->path[1] : NULL;
        int overflow;
        /* Publication coalesces and sorts each immutable atom. One/two-edge
         * cycles can use those lists directly, avoiding full-FB scans while
         * retaining exact-sized row ownership and every verification below.
         * Longer cycles always clear their dense scratch before using it. */
#if NQS_PACKED_ATOMS
        /* A published atom has at most NQS_MAX_FACTORS entries. Use the
         * same checked merge for the decoded short cycles. */
        nqs_factor left[NQS_MAX_FACTORS], right[NQS_MAX_FACTORS];
        for (uint32_t i = 0; i < first->count; ++i) left[i] = atom_factor_at(first, i);
        uint32_t right_count = second ? second->count : 0;
        for (uint32_t i = 0; i < right_count; ++i) right[i] = atom_factor_at(second, i);
        factors = short_cycle_factors(left, first->count, right, right_count,
                                      &nonzero, &overflow);
#else
        factors = short_cycle_factors(first->factors, first->count,
            second ? second->factors : NULL, second ? second->count : 0,
            &nonzero, &overflow);
#endif
        if (!factors) {
            if (overflow)
                nqs_fail(ctx, "cycle exponent exceeds its exact u32 representation");
            goto failed;
        }
    } else {
        for (uint32_t i = 0; i < ctx->base.count; ++i)
            nonzero += ctx->exponents[i] != 0;
        factors = malloc((size_t)(nonzero ? nonzero : 1) * sizeof(nqs_factor));
        if (!factors) goto failed;
        uint32_t at = 0;
        for (uint32_t i = 0; i < ctx->base.count; ++i)
            if (ctx->exponents[i]) factors[at++] = (nqs_factor){i, ctx->exponents[i]};
    }
    if (!verified(w, u, sign, factors, nonzero, 1, 1, square)) {
        free(factors);
        atomic_fetch_add_explicit(&ctx->counts.verification_failures, 1, memory_order_relaxed);
        nqs_fail(ctx, "combined cycle relation failed exact verification");
        goto failed;
    }
    if (ctx->row_count == ctx->row_capacity) {
        void *p = realloc(ctx->rows, (size_t)2 * ctx->row_capacity * sizeof(nqs_row));
        if (!p) { free(factors); goto failed; }
        ctx->rows = p; ctx->row_capacity *= 2;
    }
    nqs_row *r = ctx->rows + ctx->row_count++;
    mpz_init_set(r->u, u); mpz_init_set(r->square, square);
    r->sign = sign; r->count = nonzero; r->factors = factors;
#if NQS_SHORT_CYCLE_TRACE
    /* Explicit admission builds only; normal libraries remain quiet. */
    fprintf(stderr, "NQS_SHORT_CYCLE %u\n", short_cycle ? count : 3);
#endif
    if (ctx->row_count >= ctx->row_target)
        atomic_store_explicit(&ctx->collection_done, 1, memory_order_relaxed);
    mpz_clears(u, square, NULL);
    return 1;
failed:
    mpz_clears(u, square, NULL);
    return 0;
}

int nqs_publish(nqs_worker *w, nqs_candidate *c, uint64_t lp1, uint64_t lp2) {
    nqs_context *ctx = w->ctx;
    if (!verified(w, c->u, c->sign, c->factors, c->count, lp1, lp2, NULL)) {
        atomic_fetch_add_explicit(&ctx->counts.verification_failures, 1, memory_order_relaxed);
        nqs_fail(ctx, "atomic relation failed exact verification");
        return 0;
    }
    mpz_mod(c->u, c->u, ctx->n);
    mpz_sub(w->value, ctx->n, c->u);
    if (mpz_cmp(w->value, c->u) < 0) mpz_set(c->u, w->value);
    pthread_mutex_lock(&ctx->mutex);
    int ok = 1;
    /* The coordinator changes the target only between joined teams. Check
     * it under the publication mutex so dense in-flight blocks cannot add
     * an unbounded tail of rows beyond the admitted matrix dimension. */
    if (ctx->row_count >= ctx->row_target
        || ctx->atom_count >= ctx->config.max_relations) {
        atomic_store_explicit(&ctx->collection_done, 1, memory_order_relaxed);
        goto done;
    }
    if ((ctx->atom_count + 1) * 2 >= ctx->hash_capacity
        || (ctx->vertex_count + 2) * 2 >= ctx->hash_capacity)
        if (!hashes(ctx, 2 * ctx->hash_capacity)) { ok = 0; goto done; }
    uint32_t slot = (uint32_t)mix(mpz_get_ui(c->u)) & (ctx->hash_capacity - 1);
    while (ctx->atom_hash[slot]) {
        if (mpz_cmp(ctx->atoms[ctx->atom_hash[slot] - 1].u, c->u) == 0) goto done;
        slot = (slot + 1) & (ctx->hash_capacity - 1);
    }
    if (ctx->atom_count == ctx->atom_capacity) {
        void *p = realloc(ctx->atoms, (size_t)2 * ctx->atom_capacity * sizeof(nqs_atom));
        if (!p) { ok = 0; goto done; }
        ctx->atoms = p; ctx->atom_capacity *= 2;
    }
#if NQS_PACKED_ATOMS
    /* Keep the full-width representation if either field does not fit.
     * Packing the index into the high half preserves index sort order. */
    uint32_t packed = 1;
    for (uint32_t i = 0; i < c->count; ++i)
        if (c->factors[i].index > UINT16_MAX || c->factors[i].exponent > UINT16_MAX) {
            packed = 0;
            break;
        }
    size_t slot_bytes = packed ? sizeof(uint32_t) : sizeof(nqs_factor);
    size_t factor_bytes = (size_t)c->count * slot_bytes;
    /* Compact lists can end on a half-limb. Each payload ends after the
     * aligned read-only limbs, so the following payload is aligned too. */
    const size_t alignment = _Alignof(mp_limb_t);
    size_t limb_start = ((factor_bytes + alignment - 1) / alignment) * alignment;
    size_t limb_count = mpz_size(c->u);
    size_t limb_bytes = (limb_count ? limb_count : 1) * sizeof(mp_limb_t);
    void *factors = atom_payload(ctx, limb_start + limb_bytes);
    if (!factors) { ok = 0; goto done; }
    mp_limb_t *limbs = (mp_limb_t *)((unsigned char *)factors + limb_start);
    if (packed) {
        uint32_t *words = factors;
        for (uint32_t i = 0; i < c->count; ++i)
            words[i] = (c->factors[i].index << 16) | c->factors[i].exponent;
        qsort(words, c->count, slot_bytes, packed_factor_order);
    } else {
        memcpy(factors, c->factors, factor_bytes);
        qsort(factors, c->count, slot_bytes, factor_order);
    }
    if (limb_count) memcpy(limbs, mpz_limbs_read(c->u), limb_bytes);
    else limbs[0] = 0;
    uint32_t edge = ctx->atom_count++;
    nqs_atom *atom = ctx->atoms + edge;
    mpz_roinit_n(atom->u, limbs, (mp_size_t)limb_count);
    atom->compact_factors = (uint16_t)packed;
#else
    nqs_factor *factors = malloc((size_t)c->count * sizeof(nqs_factor));
    if (!factors) { ok = 0; goto done; }
    memcpy(factors, c->factors, (size_t)c->count * sizeof(nqs_factor));
    qsort(factors, c->count, sizeof(nqs_factor), factor_order);
    uint32_t edge = ctx->atom_count++;
    nqs_atom *atom = ctx->atoms + edge;
    mpz_init_set(atom->u, c->u);
#endif
    atom->factors = factors; atom->count = c->count; atom->sign = c->sign;
    atom->lp1 = lp1; atom->lp2 = lp2;
    ctx->atom_hash[slot] = edge + 1;
    uint32_t a = vertex(ctx, lp1), b = vertex(ctx, lp2);
    if (a == NQS_NONE || b == NQS_NONE) { ok = 0; goto done; }
    if (lp1 == 1 && lp2 == 1) atomic_fetch_add_explicit(&ctx->counts.full, 1, memory_order_relaxed);
    else if (lp1 == 1 || lp2 == 1) atomic_fetch_add_explicit(&ctx->counts.slp, 1, memory_order_relaxed);
    else atomic_fetch_add_explicit(&ctx->counts.dlp, 1, memory_order_relaxed);
    uint32_t ca = component(ctx, a), cb = component(ctx, b);
    if (ca == cb) ok = row(w, a, b, edge);
    else join(ctx, a, b, edge, ca, cb);
done:
    pthread_mutex_unlock(&ctx->mutex);
    return ok;
}

int nqs_debug_relation(nqs_context *ctx, uint32_t combined, uint32_t index,
                       char *u, char *square, size_t capacity,
                       nqs_factor *factors, uint32_t factor_capacity,
                       uint32_t *count, uint32_t *sign,
                       uint64_t *lp1, uint64_t *lp2) {
    if (!ctx || !atomic_load_explicit(&ctx->finished, memory_order_acquire)
        || combined > 1 || !u || !square || capacity < 192 || !factors
        || !count || !sign || !lp1 || !lp2) return 0;
    if (combined) {
        if (index >= ctx->row_count || factor_capacity < ctx->rows[index].count) return 0;
        nqs_row *r = ctx->rows + index;
        mpz_get_str(u, 10, r->u); mpz_get_str(square, 10, r->square);
        memcpy(factors, r->factors, (size_t)r->count * sizeof(nqs_factor));
        *count = r->count; *sign = r->sign; *lp1 = *lp2 = 1;
    } else {
        if (index >= ctx->atom_count || factor_capacity < ctx->atoms[index].count) return 0;
        nqs_atom *r = ctx->atoms + index;
        mpz_get_str(u, 10, r->u); strcpy(square, ctx->q2 ? "2" : "1");
#if NQS_PACKED_ATOMS
        for (uint32_t i = 0; i < r->count; ++i)
            factors[i] = atom_factor_at(r, i);
#else
        memcpy(factors, r->factors, (size_t)r->count * sizeof(nqs_factor));
#endif
        *count = r->count; *sign = r->sign; *lp1 = r->lp1; *lp2 = r->lp2;
    }
    return 1;
}
