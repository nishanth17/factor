#include "internal.h"
#include <stdlib.h>
#include <string.h>

typedef struct entry {
    struct entry *previous, *next, *bucket_next;
    uint64_t hash, bytes;
    size_t slot;
    polynomial_poly key;
    mpz_t value;
} entry;

struct polynomial_cache {
    entry *first, *last;
    entry **buckets;
    size_t bucket_count;
    uint64_t bytes;
};

uint64_t polynomial_cache_bytes(const polynomial_context *c)
{
    entry *item;
    uint64_t total;
    if (!c->cache) return 0;
    total = sizeof(*c->cache) + c->cache->bucket_count * sizeof(entry *);
    for (item = c->cache->first; item; item = item->next)
        total += sizeof(*item) + polynomial_poly_bytes(&item->key) +
            (uint64_t)item->value[0]._mp_alloc * sizeof(mp_limb_t);
    return total;
}

static uint64_t key_hash(const polynomial_poly *p, size_t slot)
{
    uint64_t hash = UINT64_C(1469598103934665603) ^ slot ^ p->length;
    size_t i, j;
    for (i = 0; i < p->length; i++) {
        hash = (hash ^ mpz_size(p->v[i])) * UINT64_C(1099511628211);
        for (j = 0; j < mpz_size(p->v[i]); j++)
            hash = (hash ^ mpz_getlimbn(p->v[i], j)) * UINT64_C(1099511628211);
    }
    return hash;
}

static void unlink_entry(polynomial_cache *cache, entry *item)
{
    if (item->previous) item->previous->next = item->next;
    else cache->first = item->next;
    if (item->next) item->next->previous = item->previous;
    else cache->last = item->previous;
}

static void first_entry(polynomial_cache *cache, entry *item)
{
    item->previous = NULL;
    item->next = cache->first;
    if (cache->first) cache->first->previous = item;
    else cache->last = item;
    cache->first = item;
}

static void evict(polynomial_context *c)
{
    polynomial_cache *cache = c->cache;
    entry *item = cache->last, **bucket;
    if (!item) return;
    bucket = &cache->buckets[item->hash & (cache->bucket_count - 1)];
    while (*bucket && *bucket != item) bucket = &(*bucket)->bucket_next;
    if (*bucket) *bucket = item->bucket_next;
    unlink_entry(cache, item);
    cache->bytes -= item->bytes;
    polynomial_clear(&item->key); mpz_clear(item->value); free(item);
    c->counts[C_CACHE_EVICT]++;
    c->counts[C_CACHE_BYTES] = cache->bytes;
}

void polynomial_clear_cache(polynomial_context *c)
{
    if (!c->cache) return;
    while (c->cache->last) evict(c);
    free(c->cache->buckets);
    free(c->cache);
    c->cache = NULL;
}

static int ensure_cache(polynomial_context *c)
{
    size_t buckets = 16;
    polynomial_cache *cache;
    if (c->cache || c->options.packed_cache_bytes < 4096) return POLYNOMIAL_OK;
    while (buckets < 4096 && buckets * 4096 < c->options.packed_cache_bytes) buckets *= 2;
    cache = polynomial_allocate(c, 1, sizeof(*cache));
    if (!cache) return c->error;
    cache->buckets = polynomial_allocate(c, buckets, sizeof(entry *));
    if (!cache->buckets) { free(cache); return c->error; }
    cache->bucket_count = buckets;
    cache->bytes = 512 + buckets * sizeof(entry *);
    c->cache = cache;
    return POLYNOMIAL_OK;
}

static int pack_limbs(polynomial_context *c, mpz_t out, const polynomial_poly *p, size_t slot)
{
    size_t limbs = (slot * p->length + sizeof(mp_limb_t) - 1) / sizeof(mp_limb_t);
    /* Little-endian, nail-free limbs are already the slot byte order.
     * Coefficients and the packed scratch integer have distinct owners. */
    mp_limb_t *target = mpz_limbs_write(out, limbs);
    unsigned char *raw = (unsigned char *)target;
    memset(target, 0, limbs * sizeof(*target));
    for (size_t i = 0; i < p->length; ++i) {
        mpz_srcptr coefficient = p->v[i];
        size_t width = mpz_sgn(coefficient) ?
            (mpz_sizeinbase(coefficient, 2) + 7) / 8 : 0;
        if (width > slot || polynomial_store_bytes(c, raw + slot * i, coefficient, width, 0)) {
            mpz_limbs_finish(out, 0);
            return c->error = POLYNOMIAL_INVALID;
        }
    }
    while (limbs && !target[limbs - 1]) --limbs;
    mpz_limbs_finish(out, limbs);
    return POLYNOMIAL_OK;
}

static int pack(polynomial_context *c, mpz_t out, const polynomial_poly *p, size_t slot)
{
    size_t i, written, width;
    unsigned char *raw;
    uint64_t hash = 0, bytes = 512 + p->length * (2 * slot + 128 + c->width);
    polynomial_cache *cache;
    entry *item;
    if (!p->length) { mpz_set_ui(out, 0); return POLYNOMIAL_OK; }
    if (ensure_cache(c)) return c->error;
    cache = c->cache;
    if (cache && bytes + 512 + cache->bucket_count * sizeof(entry *) <= c->options.packed_cache_bytes) {
        hash = key_hash(p, slot);
        for (item = cache->buckets[hash & (cache->bucket_count - 1)]; item; item = item->bucket_next) {
            if (item->hash != hash || item->slot != slot || item->key.length != p->length) continue;
            for (i = 0; i < p->length && mpz_cmp(item->key.v[i], p->v[i]) == 0; i++);
            if (i != p->length) continue;
            unlink_entry(cache, item); first_entry(cache, item);
            mpz_set(out, item->value);
            c->counts[C_CACHE_HIT]++;
            return POLYNOMIAL_OK;
        }
    } else cache = NULL;
    if (polynomial_direct_slots(c)) {
        if (pack_limbs(c, out, p, slot)) return c->error;
    } else {
        raw = polynomial_bytes(c, slot * p->length);
        if (!raw) return c->error;
        for (i = 0; i < p->length; i++) {
            width = mpz_sgn(p->v[i]) ? (mpz_sizeinbase(p->v[i], 2) + 7) / 8 : 0;
            if (width > slot) return c->error = POLYNOMIAL_INVALID;
            if (polynomial_codec_enabled(c)) {
                if (polynomial_store_bytes(c, raw + slot * i, p->v[i], width, 0)) return c->error;
            } else mpz_export(raw + slot * i, &written, -1, 1, 0, 0, p->v[i]);
        }
        mpz_import(out, slot * p->length, -1, 1, 0, 0, raw);
    }
    c->counts[C_PACK_BYTES] += slot * p->length;
    if (!cache) return POLYNOMIAL_OK;
    item = polynomial_allocate(c, 1, sizeof(*item));
    if (!item) return c->error;
    mpz_init(item->value);
    if (polynomial_copy(c, &item->key, p)) { mpz_clear(item->value); free(item); return c->error; }
    item->hash = hash; item->slot = slot; item->bytes = bytes;
    mpz_set(item->value, out);
    while (cache->last && cache->bytes + bytes > c->options.packed_cache_bytes) evict(c);
    first_entry(cache, item);
    i = hash & (cache->bucket_count - 1);
    item->bucket_next = cache->buckets[i]; cache->buckets[i] = item;
    cache->bytes += bytes;
    c->counts[C_CACHE_BYTES] = cache->bytes;
    return POLYNOMIAL_OK;
}

static int packed_multiply(polynomial_context *c, mpz_t out, const mpz_t a, const mpz_t b)
{
    uint64_t started = 0, elapsed;
    unsigned trace = 0;
    if (polynomial_check(c)) return c->error;
    if (c->observed) {
        trace = polynomial_trace_enter(c, P_GMP_PRODUCT);
        started = polynomial_now(c, 0);
    }
    /* This indivisible GMP operation is never described as interruptible. */
    mpz_mul(out, a, b);
    if (c->observed) {
        elapsed = polynomial_now(c, 0) - started;
        if (elapsed > c->counts[C_MAX_ATOMIC_NS]) c->counts[C_MAX_ATOMIC_NS] = elapsed;
        polynomial_trace_leave(c, trace);
    }
    c->counts[C_PACKED_MUL]++;
    c->counts[C_WORK] += ((mpz_sizeinbase(a, 2) + 63) / 64) * ((mpz_sizeinbase(b, 2) + 63) / 64);
    return polynomial_check(c);
}

static int load_limb_slot(polynomial_context *c, mpz_ptr out,
                           const unsigned char *source, size_t available,
                           size_t slot, size_t index)
{
    size_t offset = slot * index;
    size_t width = offset < available ? available - offset : 0;
    if (width > slot) width = slot;
    return polynomial_load_bytes(c, out, width ? source + offset : NULL, width, 0);
}

#if GMP_NUMB_BITS == 64
static size_t prepare_packed_reciprocal(polynomial_context *c)
{
    if (c->execution != POLYNOMIAL_DIRECT_MODE) return 0;
    if (c->packed_reciprocal_limbs) return c->packed_reciprocal_limbs;
    size_t k = mpz_size(c->n);
    if (k < 4 || k > 5 || !mpz_odd_p(c->n)) return 0;

    /* The context owns a single modulus throughout its life. For an odd
     * k-limb modulus, floor(2^(128k)/n) fits in k+1 limbs. */
    mpz_t inverse;
    mpz_init_set_ui(inverse, 1);
    mpz_mul_2exp(inverse, inverse, 2 * GMP_NUMB_BITS * k);
    mpz_fdiv_q(inverse, inverse, c->n);
    if (mpz_size(inverse) == k + 1) {
        memcpy(c->packed_reciprocal, mpz_limbs_read(inverse),
               (k + 1) * sizeof(mp_limb_t));
        c->packed_reciprocal_limbs = k;
    }
    mpz_clear(inverse);
    return c->packed_reciprocal_limbs;
}

static void reduce_packed_slot(polynomial_context *c, mpz_ptr out, mpz_srcptr value,
                               size_t k)
{
    size_t size = mpz_size(value);
    if (size > 2 * k) {
        mpz_mod(out, value, c->n);
        return;
    }
    if (size < k) {
        mpz_set(out, value);
        return;
    }

    const mp_limb_t *modulus = mpz_limbs_read(c->n);
    mp_limb_t input[10] = {0}, quotient[12], product[11], residual[6];
    memcpy(input, mpz_limbs_read(value), size * sizeof(*input));

    /* Barrett estimates the quotient at most two below the true one.
     * The low k+1 limbs contain the whole nonnegative residual. */
    mpn_mul_n(quotient, input + k - 1, c->packed_reciprocal, k + 1);
    mpn_mul(product, quotient + k + 1, k + 1, modulus, k);
    mpn_sub_n(residual, input, product, k + 1);
    unsigned corrected = 0;
    while (residual[k] || mpn_cmp(residual, modulus, k) >= 0) {
        if (corrected++ == 2) {
            mpz_mod(out, value, c->n);
            return;
        }
        residual[k] -= mpn_sub_n(residual, residual, modulus, k);
    }
    memcpy(mpz_limbs_write(out, k), residual, k * sizeof(*residual));
    mpz_limbs_finish(out, k);
}
#endif

static int reduce_limb_slots(polynomial_context *c, polynomial_poly *out, mpz_srcptr value,
                              mpz_ptr digit, size_t slot, size_t count,
                              size_t start, size_t stop)
{
    if (start > stop || (c->options.decode_window && start > count) ||
        mpz_sgn(value) < 0 ||
        (mpz_sgn(value) && mpz_sizeinbase(value, 2) > 8 * slot * count)) {
        return c->error = POLYNOMIAL_INVALID;
    }
    if (polynomial_resize(c, out, stop - start)) return c->error;

    /* The packed product lives for the entire decode. Reduce each slot
     * through a single scratch integer into the canonical output owners. */
    const unsigned char *source = (const unsigned char *)mpz_limbs_read(value);
    size_t available = mpz_size(value) * sizeof(mp_limb_t);
    size_t end = stop < count ? stop : count;
    size_t first_digit = c->options.decode_window ? start : 0;
    size_t last_digit = c->options.decode_window ? end : count;
#if GMP_NUMB_BITS == 64
    size_t reciprocal = prepare_packed_reciprocal(c);
#endif
    for (size_t i = first_digit; i < last_digit; ++i) {
        if (load_limb_slot(c, digit, source, available, slot, i)) return c->error;
        if (i >= start && i < stop) {
#if GMP_NUMB_BITS == 64
            if (reciprocal) {
                reduce_packed_slot(c, out->v[i - start], digit, reciprocal);
                continue;
            }
#endif
            mpz_mod(out->v[i - start], digit, c->n);
        }
    }
    for (size_t i = end < start ? start : end; i < stop; ++i) {
        mpz_set_ui(out->v[i - start], 0);
    }
    c->counts[C_UNPACK_BYTES] += slot * count;
    c->counts[C_DECODE] += last_digit - first_digit;
    c->counts[C_WORK] += last_digit - first_digit + stop - start;
    return POLYNOMIAL_OK;
}

static int digit_window(polynomial_context *c, polynomial_poly *out, const mpz_t value,
                         size_t slot, size_t count, size_t start, size_t stop)
{
    size_t i, written;
    unsigned char *raw;
    if (start > stop || stop > count || mpz_sgn(value) < 0 ||
        (mpz_sgn(value) && mpz_sizeinbase(value, 2) > 8 * slot * count))
        return c->error = POLYNOMIAL_INVALID;
    if (!count) return polynomial_resize(c, out, 0);
    if (polynomial_direct_slots(c)) {
        const unsigned char *source = (const unsigned char *)mpz_limbs_read(value);
        size_t available = mpz_size(value) * sizeof(mp_limb_t);
        if (polynomial_resize(c, out, stop - start)) return c->error;
        for (i = start; i < stop; ++i) {
            if (load_limb_slot(c, out->v[i - start], source, available, slot, i)) {
                return c->error;
            }
        }
    } else {
        raw = polynomial_bytes(c, slot * count);
        if (!raw || polynomial_resize(c, out, stop - start)) return c->error;
        mpz_export(raw, &written, -1, 1, 0, 0, value);
        for (i = start; i < stop; i++) {
            if (polynomial_codec_enabled(c)) {
                if (polynomial_load_bytes(c, out->v[i - start], raw + slot * i, slot, 0)) return c->error;
            } else mpz_import(out->v[i - start], slot, -1, 1, 0, 0, raw + slot * i);
        }
    }
    c->counts[C_UNPACK_BYTES] += slot * count;
    c->counts[C_DECODE] += stop - start;
    c->counts[C_WORK] += stop - start;
    return POLYNOMIAL_OK;
}

static int digits(polynomial_context *c, polynomial_poly *out, const mpz_t value,
                   size_t slot, size_t count)
{
    return digit_window(c, out, value, slot, count, 0, count);
}

/* Two-point Kronecker substitution evaluates the inputs at opposite
 * integer bases. The sum and difference of the two products separate
 * even and odd coefficients before any modular reduction. */
static int parity(polynomial_context *c, mpz_t even, mpz_t odd,
                    const polynomial_poly *a, const polynomial_poly *b, size_t slot)
{
    size_t mark = c->scratch.used, i;
    polynomial_poly *ae, *ao, *be, *bo, *values;
    if (!(ae = polynomial_temp(c, (a->length + 1) / 2)) || !(ao = polynomial_temp(c, a->length / 2)) ||
        !(be = polynomial_temp(c, (b->length + 1) / 2)) || !(bo = polynomial_temp(c, b->length / 2)) ||
        !(values = polynomial_temp(c, 8))) goto done;
    for (i = 0; i < a->length; i++) mpz_set((i & 1 ? ao : ae)->v[i / 2], a->v[i]);
    for (i = 0; i < b->length; i++) mpz_set((i & 1 ? bo : be)->v[i / 2], b->v[i]);
    if (pack(c, values->v[0], ae, 2 * slot) || pack(c, values->v[1], ao, 2 * slot) ||
        pack(c, values->v[2], be, 2 * slot) || pack(c, values->v[3], bo, 2 * slot)) goto done;
    mpz_mul_2exp(values->v[1], values->v[1], 8 * slot);
    mpz_mul_2exp(values->v[3], values->v[3], 8 * slot);
    mpz_add(values->v[4], values->v[0], values->v[1]);
    mpz_add(values->v[5], values->v[2], values->v[3]);
    mpz_sub(values->v[6], values->v[0], values->v[1]);
    mpz_sub(values->v[7], values->v[2], values->v[3]);
    if (packed_multiply(c, even, values->v[4], values->v[5]) ||
        packed_multiply(c, odd, values->v[6], values->v[7])) goto done;
    mpz_sub(values->v[0], even, odd); mpz_add(even, even, odd);
    /* Exact integer divisions; no inversion of 2 in the composite ring. */
    mpz_fdiv_q_2exp(even, even, 1);
    mpz_fdiv_q_2exp(odd, values->v[0], 1 + 8 * slot);
done:
    c->scratch.used = mark;
    return c->error;
}

/* Reciprocal Kronecker substitution packs coefficients tightly in both
 * directions. Carries in the forward and reversed products reveal the
 * two halves of each coefficient. */
static int recover(polynomial_context *c, polynomial_poly *out, const mpz_t forward,
                     const mpz_t reverse, size_t slot, size_t count)
{
    size_t mark = c->scratch.used, i;
    unsigned carry = 0, epsilon;
    polynomial_poly *u, *w, *values;
    if (!count) return polynomial_resize(c, out, 0);
    if (!(u = polynomial_temp(c, 1)) || !(w = polynomial_temp(c, 1)) || !(values = polynomial_temp(c, 5))) goto done;
    if (digits(c, u, forward, slot, count + 1) || digits(c, w, reverse, slot, count + 1) ||
        polynomial_resize(c, out, count)) goto done;
    mpz_set_ui(values->v[0], 0); mpz_set(values->v[1], u->v[0]);
    for (i = 0; i < count; i++) {
        epsilon = i + 1 < count && mpz_cmp(values->v[1], w->v[count - i - 1]) > 0;
        mpz_sub(values->v[2], w->v[count - i], values->v[0]);
        mpz_sub_ui(values->v[2], values->v[2], epsilon);
        mpz_fdiv_r_2exp(values->v[2], values->v[2], 8 * slot);
        mpz_mul_2exp(out->v[i], values->v[2], 8 * slot);
        mpz_add(out->v[i], out->v[i], values->v[1]);
        if (i + 1 < count) {
            mpz_sub(values->v[3], u->v[i + 1], values->v[2]);
            mpz_sub_ui(values->v[3], values->v[3], carry);
            mpz_fdiv_r_2exp(values->v[3], values->v[3], 8 * slot);
            mpz_add(values->v[4], values->v[2], values->v[3]);
            mpz_add_ui(values->v[4], values->v[4], carry);
            mpz_sub(values->v[4], values->v[4], u->v[i + 1]);
            mpz_fdiv_q_2exp(values->v[4], values->v[4], 8 * slot);
            carry = (unsigned)mpz_get_ui(values->v[4]);
            if (carry > 1) { c->error = POLYNOMIAL_INVALID; goto done; }
            mpz_set(values->v[0], values->v[1]); mpz_set(values->v[1], values->v[3]);
        }
    }
done:
    c->scratch.used = mark;
    return c->error;
}

/* Large products use exact NTT convolution where the requested window
 * admits a shorter cyclic period. Other windows use Kronecker packing
 * and GMP multiplication. The slot bound prevents an ordinary packed
 * product from carrying into a neighboring coefficient. */
static int polynomial_packed_body(polynomial_context *c, polynomial_poly *out, const polynomial_poly *a,
               const polynomial_poly *b, size_t start, size_t stop)
{
    size_t mark = c->scratch.used, bytes_mark = c->buffers_used;
    size_t bits, slot, length = a->length + b->length - 1, i, divisor, parity_index;
    size_t origin = 0, end = stop < length ? stop : length, even_start, odd_start;
    polynomial_poly *values, *coefficients, *ar, *br, *even, *odd;
    if (polynomial_check(c)) return c->error;
    if (c->execution >= POLYNOMIAL_RNS_MODE && polynomial_direct_slots(c)) {
        if (!start && stop == length) {
            size_t period = polynomial_rns_monic_period(c, a, b, length);
            if (period) return polynomial_rns_monic(c, out, a, b, period);
        }
        size_t period = polynomial_rns_period(c, a, b, start, stop, length);
        if (period) return polynomial_rns_window(c, out, a, b, start, stop, period);
    }
    if (!(values = polynomial_temp(c, 8)) || !(coefficients = polynomial_temp(c, 1)) ||
        !(ar = polynomial_temp(c, 1)) || !(br = polynomial_temp(c, 1)) ||
        !(even = polynomial_temp(c, 1)) || !(odd = polynomial_temp(c, 1))) goto done;
    mpz_mul_ui(values->v[0], c->coefficient_square, a->length < b->length ? a->length : b->length);
    bits = mpz_sizeinbase(values->v[0], 2);
    if (c->options.packing == 0) {
        slot = (bits + 7) / 8;
        if (pack(c, values->v[1], a, slot) || pack(c, values->v[2], b, slot) ||
            packed_multiply(c, values->v[3], values->v[1], values->v[2])) goto done;
        if (polynomial_direct_slots(c)) {
            reduce_limb_slots(c, out, values->v[3], values->v[4],
                              slot, length, start, stop);
            goto done;
        }
        if (c->options.decode_window) {
            origin = start;
            if (digit_window(c, coefficients, values->v[3], slot, length, start, end)) goto done;
        } else if (digits(c, coefficients, values->v[3], slot, length)) goto done;
    } else if (c->options.packing == 1) {
        slot = (bits + 15) / 16;
        if (parity(c, values->v[1], values->v[2], a, b, slot)) goto done;
        if (c->options.decode_window) {
            origin = start; even_start = (start + 1) / 2; odd_start = start / 2;
            if (digit_window(c, even, values->v[1], 2 * slot, (length + 1) / 2, even_start, (end + 1) / 2) ||
                digit_window(c, odd, values->v[2], 2 * slot, length / 2, odd_start, end / 2) ||
                polynomial_resize(c, coefficients, end - start)) goto done;
            for (i = start; i < end; i++)
                mpz_set(coefficients->v[i - start], (i & 1 ? odd : even)->v[i / 2 - (i & 1 ? odd_start : even_start)]);
        } else {
            if (digits(c, even, values->v[1], 2 * slot, (length + 1) / 2) ||
                (length > 1 && digits(c, odd, values->v[2], 2 * slot, length / 2)) ||
                polynomial_resize(c, coefficients, length)) goto done;
            for (i = 0; i < length; i++) mpz_set(coefficients->v[i], (i & 1 ? odd : even)->v[i / 2]);
        }
    } else {
        divisor = c->options.packing == 2 ? 16 : 32;
        slot = (bits + divisor - 1) / divisor;
        mpz_set_ui(values->v[5], 1);
        mpz_mul_2exp(values->v[5], values->v[5], divisor / 2 * slot);
        mpz_sub_ui(values->v[6], values->v[5], 1);
        mpz_mul(values->v[6], values->v[6], values->v[5]);
        if (mpz_cmp(values->v[0], values->v[6]) >= 0) slot++;
        if (polynomial_slice(c, ar, a, 0, a->length, 1) || polynomial_slice(c, br, b, 0, b->length, 1)) goto done;
        if (c->options.packing == 2) {
            if (pack(c, values->v[1], a, slot) || pack(c, values->v[2], b, slot) ||
                packed_multiply(c, values->v[3], values->v[1], values->v[2]) ||
                pack(c, values->v[1], ar, slot) || pack(c, values->v[2], br, slot) ||
                packed_multiply(c, values->v[4], values->v[1], values->v[2]) ||
                recover(c, coefficients, values->v[3], values->v[4], slot, length)) goto done;
        } else {
            if (parity(c, values->v[1], values->v[2], a, b, slot) ||
                parity(c, values->v[3], values->v[4], ar, br, slot)) goto done;
            if (!(length & 1)) mpz_swap(values->v[3], values->v[4]);
            if (recover(c, even, values->v[1], values->v[3], 2 * slot, (length + 1) / 2) ||
                recover(c, odd, values->v[2], values->v[4], 2 * slot, length / 2) ||
                polynomial_resize(c, coefficients, length)) goto done;
            for (i = 0; i < length; i++) {
                parity_index = i & 1;
                mpz_set(coefficients->v[i], (parity_index ? odd : even)->v[i / 2]);
            }
        }
    }
    if (polynomial_resize(c, out, stop - start)) goto done;
    for (i = start; i < stop; i++) {
        if (i < length) mpz_mod(out->v[i - start], coefficients->v[i - origin], c->n);
        else mpz_set_ui(out->v[i - start], 0);
    }
    c->counts[C_WORK] += stop - start;
done:
    c->scratch.used = mark;
    c->buffers_used = bytes_mark;
    return c->error;
}

int polynomial_packed(polynomial_context *c, polynomial_poly *out, const polynomial_poly *a,
               const polynomial_poly *b, size_t start, size_t stop)
{
    unsigned trace = c->observed ? polynomial_trace_enter(c, P_PACKING) : 0;
    int status = polynomial_packed_body(c, out, a, b, start, stop);
    polynomial_trace_leave(c, trace);
    return c->error ? c->error : status;
}
