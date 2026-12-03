#include "internal.h"
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

unsigned f3_abi(void) { return 1; }
const char *f3_gmp_version(void) { return gmp_version; }
#ifndef F3_BUILD_ID
#define F3_BUILD_ID "unbuilt"
#endif
const char *f3_build_id(void) { return F3_BUILD_ID; }

void *f3_allocate(f3_context *c, size_t count, size_t size)
{
    void *value;
    if (size && count > SIZE_MAX / size) {
        c->error = F3_INVALID;
        return NULL;
    }
    c->counts[C_ALLOC]++;
    if (c->allocation_failure && --c->allocation_failure == 0) {
        c->error = F3_ALLOC;
        return NULL;
    }
    value = calloc(count ? count : 1, size ? size : 1);
    if (!value) c->error = F3_ALLOC;
    return value;
}

/* Arithmetic cooperatively polls at safe boundaries. Coalescing bounds
 * callback traffic during recursive products. The context keeps
 * its own scratch across successive work slices. */
int f3_check(f3_context *c)
{
    struct timespec clock;
    uint64_t now = 0;
    unsigned trace;
    if (c->error) return c->error;
    if (c->coalesce) {
        if (clock_gettime(CLOCK_MONOTONIC, &clock)) return c->error = F3_INVALID;
        now = (uint64_t)clock.tv_sec * UINT64_C(1000000000) + clock.tv_nsec;
        c->poll_actions++;
        if (c->last_poll_ns && c->poll_actions < 128 && now - c->last_poll_ns < UINT64_C(5000000)) return F3_OK;
    }
    c->counts[C_POLL]++;
    trace = c->observed ? f3_trace_enter(c, P_POLL) : 0;
    if (c->poll && c->poll(c->opaque)) c->error = F3_CANCELLED;
    f3_trace_leave(c, trace);
    if (c->coalesce) {
        if (clock_gettime(CLOCK_MONOTONIC, &clock)) return c->error = F3_INVALID;
        c->last_poll_ns = (uint64_t)clock.tv_sec * UINT64_C(1000000000) + clock.tv_nsec;
        c->poll_actions = 0;
    }
    return c->error;
}

int f3_poll_mode(f3_context *c, unsigned coalesce)
{
    if (!c || coalesce > 1) return F3_INVALID;
    if (atomic_exchange(&c->busy, 1)) return F3_BUSY;
    c->coalesce = coalesce;
    c->last_poll_ns = 0; c->poll_actions = 0;
    atomic_store(&c->busy, 0);
    return F3_OK;
}

unsigned char *f3_bytes(f3_context *c, size_t length)
{
    f3_buffer *buffer;
    unsigned char *data;
    if (c->buffers_used >= 24) { c->error = F3_INVALID; return NULL; }
    buffer = &c->buffers[c->buffers_used++];
    if (buffer->capacity < length) {
        data = f3_allocate(c, length, 1);
        if (!data) return NULL;
        free(buffer->data);
        buffer->data = data;
        buffer->capacity = length;
    }
    if (length) memset(buffer->data, 0, length);
    return buffer->data;
}

int f3_resize(f3_context *c, f3_poly *p, size_t length)
{
    size_t i, capacity;
    mpz_t *values;
    if (c->error) return c->error;
    if (length > 32769) return c->error = F3_INVALID;
    if (length > p->capacity) {
        capacity = length;
        values = f3_allocate(c, capacity, sizeof(mpz_t));
        if (!values) return c->error;
        /* Move mpz owners without copying their retained limb allocations. */
        for (i = 0; i < p->capacity; i++) values[i][0] = p->v[i][0];
        for (; i < capacity; i++) mpz_init(values[i]);
        free(p->v);
        p->v = values;
        p->capacity = capacity;
    }
    p->length = length;
    return F3_OK;
}

void f3_clear(f3_poly *p)
{
    size_t i;
    for (i = 0; i < p->capacity; i++) mpz_clear(p->v[i]);
    free(p->v);
    memset(p, 0, sizeof(*p));
}

f3_poly *f3_temp(f3_context *c, size_t length)
{
    f3_arena *arena = &c->scratch;
    f3_poly **slots, *value;
    size_t capacity;
    if (c->error) return NULL;
    if (arena->used == arena->capacity) {
        capacity = arena->capacity ? 2 * arena->capacity : 32;
        slots = f3_allocate(c, capacity, sizeof(*slots));
        if (!slots) return NULL;
        if (arena->count) memcpy(slots, arena->slots, arena->count * sizeof(*slots));
        free(arena->slots);
        arena->slots = slots;
        arena->capacity = capacity;
    }
    if (arena->used == arena->count) {
        value = f3_allocate(c, 1, sizeof(*value));
        if (!value) return NULL;
        arena->slots[arena->count++] = value;
    }
    value = arena->slots[arena->used++];
    if (f3_resize(c, value, length)) return NULL;
    return value;
}

int f3_copy(f3_context *c, f3_poly *out, const f3_poly *input)
{
    size_t i;
    if (out == input) return F3_OK;
    if (f3_resize(c, out, input->length)) return c->error;
    for (i = 0; i < input->length; i++) mpz_set(out->v[i], input->v[i]);
    c->counts[C_COPY] += input->length;
    c->counts[C_WORK] += input->length;
    return F3_OK;
}

int f3_slice(f3_context *c, f3_poly *out, const f3_poly *input,
             size_t start, size_t length, int reverse)
{
    size_t i, index;
    if (out == input) return c->error = F3_INVALID;
    if (f3_resize(c, out, length)) return c->error;
    for (i = 0; i < length; i++) {
        index = reverse ? start + length - 1 - i : start + i;
        if (index < input->length) mpz_set(out->v[i], input->v[index]);
        else mpz_set_ui(out->v[i], 0);
    }
    c->counts[C_COPY] += length;
    c->counts[C_WORK] += length;
    return F3_OK;
}

void f3_trim(f3_poly *p)
{
    while (p->length > 1 && mpz_sgn(p->v[p->length - 1]) == 0) p->length--;
}

int f3_import(f3_context *c, f3_poly *out,
              const unsigned char *data, size_t count)
{
    size_t i;
    if (!data || !count || count > 32769) return c->error = F3_INVALID;
    if (f3_resize(c, out, count)) return c->error;
    for (i = 0; i < count; i++) {
        if (f3_codec_enabled(c)) {
            if (f3_load_bytes(c, out->v[i], data + i * c->width, c->width, 1)) return c->error;
        } else mpz_import(out->v[i], c->width, 1, 1, 0, 0, data + i * c->width);
        if (mpz_cmp(out->v[i], c->n) >= 0) return c->error = F3_INVALID;
        c->counts[C_COPY]++; c->counts[C_WORK]++;
    }
    return F3_OK;
}

int f3_valid_options(const f3_options *o)
{
    if (!o) return 0;
    unsigned values[] = {o->monic_products, o->decode_window, o->giant_reuse,
        o->selective_normalization, o->tight_inverse, o->target_inverse,
        o->crop_windows, o->prune_clipped, o->monic_windows, o->small_kernels};
    size_t i;
    for (i = 0; i < sizeof(values) / sizeof(values[0]); i++) if (values[i] > 1) return 0;
    return o->evaluation <= 1 && o->products <= 2 && o->packing <= 3 &&
        o->tree_layout <= F3_TREE_COMPACT && o->evaluation_block_size <= 8192 &&
        o->middle_cutoff >= 8 && o->middle_cutoff <= 256 &&
        (o->products || o->middle_cutoff == 32) && o->packed_cache_bytes <= 64 * 1024 * 1024;
}

int f3_matches_options(const f3_context *c, const f3_options *o)
{
    if (!c || !o) return 0;
    const f3_options *a = &c->options;
    return a->evaluation == o->evaluation && a->products == o->products &&
        a->packing == o->packing && a->tree_layout == o->tree_layout &&
        a->monic_products == o->monic_products && a->decode_window == o->decode_window &&
        a->giant_reuse == o->giant_reuse &&
        a->selective_normalization == o->selective_normalization &&
        a->tight_inverse == o->tight_inverse && a->target_inverse == o->target_inverse &&
        a->crop_windows == o->crop_windows && a->prune_clipped == o->prune_clipped &&
        a->monic_windows == o->monic_windows && a->small_kernels == o->small_kernels &&
        a->evaluation_block_size == o->evaluation_block_size &&
        a->middle_cutoff == o->middle_cutoff &&
        a->packed_cache_bytes == o->packed_cache_bytes;
}

f3_context *f3_create(const unsigned char *n, size_t nbytes,
                      const f3_options *options, f3_poll poll, void *opaque)
{
    f3_context *c;
    if (!n || !nbytes || nbytes > 64 || (nbytes > 1 && n[0] == 0) ||
        !f3_valid_options(options)) return NULL;
    c = calloc(1, sizeof(*c));
    if (!c) return NULL;
    atomic_init(&c->busy, 0);
    mpz_init(c->n);
    mpz_init(c->factor);
    mpz_init(c->coefficient_square);
    mpz_import(c->n, nbytes, 1, 1, 0, 0, n);
    if (mpz_cmp_ui(c->n, 2) < 0) { f3_destroy(c); return NULL; }
    c->width = (mpz_sizeinbase(c->n, 2) + 7) / 8;
    mpz_sub_ui(c->coefficient_square, c->n, 1);
    mpz_mul(c->coefficient_square, c->coefficient_square, c->coefficient_square);
    c->options = *options;
    c->poll = poll;
    c->opaque = opaque;
    return c;
}

void f3_destroy(f3_context *c)
{
    size_t i;
    if (!c) return;
    f3_clear_tree(c->tree);
    f3_clear_tree(c->working_tree);
    f3_clear_cache(c);
    f3_rns_release(c);
    for (i = 0; i < c->scratch.count; i++) {
        f3_clear(c->scratch.slots[i]);
        free(c->scratch.slots[i]);
    }
    free(c->scratch.slots);
    for (i = 0; i < 24; i++) free(c->buffers[i].data);
    f3_clear(&c->output); f3_clear(&c->roots); f3_clear(&c->h);
    f3_clear(&c->inverse); f3_clear(&c->point); f3_clear(&c->curve_coefficients);
    f3_clear(&c->giant_cursor);
    free(c->babies);
    mpz_clear(c->n); mpz_clear(c->factor); mpz_clear(c->coefficient_square);
    free(c);
}

size_t f3_output_count(const f3_context *c) { return c ? c->output.length : 0; }
size_t f3_output_bytes(const f3_context *c) { return c ? c->output.length * c->width : 0; }
uint64_t f3_counter(const f3_context *c, unsigned index) { return c && index < C_COUNT ? c->counts[index] : 0; }

int f3_fail_allocation(f3_context *c, uint64_t after)
{
    if (!c || c->busy) return F3_BUSY;
    c->allocation_failure = after;
    return F3_OK;
}

int f3_output(f3_context *c, unsigned char *out, size_t bytes)
{
    size_t i, count, width;
    if (!c || c->busy || !out || bytes != f3_output_bytes(c)) return F3_INVALID;
    memset(out, 0, bytes);
    for (i = 0; i < c->output.length; i++) {
        width = mpz_sgn(c->output.v[i]) ? (mpz_sizeinbase(c->output.v[i], 2) + 7) / 8 : 0;
        if (f3_codec_enabled(c)) {
            if (f3_store_bytes(c, out + i * c->width + c->width - width, c->output.v[i], width, 1)) return c->error;
        } else mpz_export(out + i * c->width + c->width - width, &count, 1, 1, 0, 0, c->output.v[i]);
        c->counts[C_COPY]++; c->counts[C_WORK]++;
    }
    return F3_OK;
}
