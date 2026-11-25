#include "internal.h"
#include <stdlib.h>
#include <string.h>

typedef struct { uint64_t low, high; } nqs_words;

static uint32_t euclid_inverse(uint32_t a, uint32_t p) {
    uint32_t old_r = p, r = a;
    int64_t old_t = 0, t = 1;
    /* Euclidean convergent coefficients have |t|<=p. For p<=2,000,000,
     * q<=p proves |q*t|<=4e12 and the subtraction fits signed64. The final
     * coefficient lies strictly between -p and p; one addition normalizes. */
    while (r) {
        uint32_t q = old_r / r, next_r = old_r - q * r;
        int64_t next_t = old_t - (int64_t)q * t;
        old_r = r; r = next_r;
        old_t = t; t = next_t;
    }
    if (old_r != 1) return 0;
    return (uint32_t)(old_t < 0 ? old_t + p : old_t);
}

static uint32_t family_inverse(uint32_t a, uint32_t p) {
    /* Setup registers primes and calls only for nonzero a mod p; distinct
     * A factors establish the same unit precondition for CRT terms. */
    if (NQS_EUCLID_INVERSE && p <= 2000000) return euclid_inverse(a, p);
    return nqs_pow32(a, p - 2, p);
}

int nqs_debug_euclid_inverse(uint32_t a, uint32_t p, uint32_t *result) {
    if (!result || p < 2 || p > 2000000 || !a || a >= p) return 0;
    uint32_t inverse = euclid_inverse(a, p);
    if (!inverse) return 0;
    *result = inverse;
    return 1;
}

static uint32_t word_remainder64(uint64_t value, uint32_t p,
                                  const nqs_word_modulus *modulus) {
    /* floor(2^64/p) underestimates the true quotient by at most one.
     * Therefore q*p <= value and the unsigned remainder is below 2*p. */
    uint64_t q = (uint64_t)((__uint128_t)value * modulus->reciprocal >> 64);
    uint64_t r = value - q * p;
    return (uint32_t)(r >= p ? r - p : r);
}

static uint32_t word_remainder(nqs_words value, uint32_t p,
                                const nqs_word_modulus *modulus) {
    uint64_t high = word_remainder64(value.high, p, modulus);
    uint64_t low = word_remainder64(value.low, p, modulus);
    /* Each reduced word and radix is below p, so this is <= p*(p-1).
     * That fits u64 even for the primitive's full u32 modulus domain. */
    return word_remainder64(high * modulus->radix64 + low, p, modulus);
}

static uint32_t wide_remainder(nqs_words low, uint64_t top, uint32_t p,
                                 const nqs_word_modulus *modulus) {
    uint64_t remainder = word_remainder(low, p, modulus);
    if (!top) return (uint32_t)remainder;
    uint64_t reduced = word_remainder64(top, p, modulus);
    /* Both reduced words and radix are below p. This sum is at most
     * p*(p-1), within u64 even for the fixture's full u32 modulus domain. */
    return word_remainder64(reduced * modulus->radix128 + remainder, p, modulus);
}

static int export_wide_words(mpz_srcptr value, nqs_words *low, uint64_t *top) {
#if GMP_NUMB_BITS == 64
    if (mpz_sgn(value) < 0 || mpz_sizeinbase(value, 2) > 192) return 0;
    low->low = (uint64_t)mpz_getlimbn(value, 0);
    low->high = (uint64_t)mpz_getlimbn(value, 1);
    *top = (uint64_t)mpz_getlimbn(value, 2);
    return 1;
#else
    (void)value; (void)low; (void)top;
    return 0;
#endif
}

int nqs_debug_word_remainder192(uint64_t low, uint64_t middle, uint64_t top,
                                 uint32_t p, uint32_t *result) {
    if (p < 2 || !result) return 0;
    uint64_t mu = (uint64_t)(((__uint128_t)1 << 64) / p);
    uint32_t radix = (uint32_t)(UINT64_C(0) - mu * p);
    nqs_word_modulus modulus = {mu, radix, (uint32_t)((uint64_t)radix * radix % p)};
    *result = wide_remainder((nqs_words){low, middle}, top, p, &modulus);
    return 1;
}

int nqs_debug_word_export192(const char *decimal, uint64_t *words, size_t length) {
    if (!decimal || !words || length != 3) return 0;
    size_t bytes = strlen(decimal);
    if (!bytes || bytes > 192) return 0;
    for (size_t i = decimal[0] == '-'; i < bytes; ++i)
        if (decimal[i] < '0' || decimal[i] > '9') return 0;
    mpz_t value;
    mpz_init(value);
    nqs_words low;
    uint64_t top;
    int ok = !mpz_set_str(value, decimal, 10) && export_wide_words(value, &low, &top);
    if (ok) { words[0] = low.low; words[1] = low.high; words[2] = top; }
    mpz_clear(value);
    return ok;
}

static int export_words(mpz_srcptr value, nqs_words *words) {
#if GMP_NUMB_BITS == 64
    if (mpz_sgn(value) < 0 || mpz_sizeinbase(value, 2) > 128) return 0;
    words->low = (uint64_t)mpz_getlimbn(value, 0);
    words->high = (uint64_t)mpz_getlimbn(value, 1);
    return 1;
#else
    (void)value; (void)words;
    return 0;
#endif
}

int nqs_debug_word_remainder(uint64_t low, uint64_t high, uint32_t p,
                              uint32_t *result) {
    if (p < 2 || !result) return 0;
    uint64_t mu = (uint64_t)(((__uint128_t)1 << 64) / p);
    nqs_word_modulus modulus = {mu, (uint32_t)(UINT64_C(0) - mu * p), 0};
    *result = word_remainder((nqs_words){low, high}, p, &modulus);
    return 1;
}

int nqs_debug_word_export(const char *decimal, uint64_t *low, uint64_t *high) {
    if (!decimal || !low || !high) return 0;
    uintptr_t first = (uintptr_t)low, second = (uintptr_t)high;
    if ((first <= second ? second - first : first - second) < sizeof(*low))
        return 0;
    size_t length = strlen(decimal);
    if (!length || length > 192) return 0;
    for (size_t i = decimal[0] == '-'; i < length; ++i)
        if (decimal[i] < '0' || decimal[i] > '9') return 0;

    mpz_t value;
    mpz_init(value);
    nqs_words words;
    int ok = !mpz_set_str(value, decimal, 10) && export_words(value, &words);
    if (ok) { *low = words.low; *high = words.high; }
    mpz_clear(value);
    return ok;
}

int nqs_debug_word_mode(nqs_context *ctx, uint32_t force_gmp) {
    if (!ctx || !NQS_WORD_ROOTS || !ctx->base.word_moduli || force_gmp > 1)
        return 0;
    pthread_mutex_lock(&ctx->mutex);
    int ok = !ctx->started && !atomic_load_explicit(&ctx->stop, memory_order_relaxed);
    if (ok) {
        ctx->debug_word_observer = 1;
        ctx->debug_word_fallback = force_gmp;
        atomic_store_explicit(&ctx->word_families, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->gmp_families, 0, memory_order_relaxed);
    }
    pthread_mutex_unlock(&ctx->mutex);
    return ok;
}

int nqs_debug_word_counts(nqs_context *ctx, uint64_t *counts, size_t length) {
    if (!ctx || !counts || length != 2) return 0;
    counts[0] = atomic_load_explicit(&ctx->word_families, memory_order_relaxed);
    counts[1] = atomic_load_explicit(&ctx->gmp_families, memory_order_relaxed);
    return 1;
}

#if NQS_ACTIVE_GRAY_ROWS
#ifndef NQS_GRAY_ROWS_REALLOC
#define NQS_GRAY_ROWS_REALLOC realloc
#endif

static int reserve_gray_rows(nqs_poly *poly, uint32_t count, uint32_t rows) {
    /* Base count belongs to this owner and never changes. Keep the greatest
     * row count seen across its families; a failed grow preserves ownership.
     * At most 19*60000*4 bytes are requested, within size_t. A moving realloc
     * can temporarily retain both tables; it remains cooperatively observed. */
    if (!count || count > 60000 || !rows || rows >= NQS_MAX_A) return 0;
    if (rows > poly->increment_rows) {
        void *next = NQS_GRAY_ROWS_REALLOC(
            poly->increments, (size_t)rows * count * sizeof(uint32_t));
        if (!next) return 0;
        poly->increments = next;
        poly->increment_rows = rows;
    }
    return 1;
}
#endif

int nqs_poly_init(nqs_poly *poly, uint32_t count) {
    memset(poly, 0, sizeof(*poly));
    mpz_inits(poly->a, poly->b, poly->c, poly->tmp, poly->quotient, NULL);
    for (uint32_t j = 0; j < NQS_MAX_A; ++j) mpz_init(poly->terms[j]);
    poly->root1 = malloc(count * sizeof(uint32_t));
    poly->root2 = malloc(count * sizeof(uint32_t));
#if NQS_ACTIVE_GRAY_ROWS
    return poly->root1 && poly->root2;
#else
    poly->increments = malloc((size_t)NQS_MAX_A * count * sizeof(uint32_t));
    return poly->root1 && poly->root2 && poly->increments;
#endif
}

void nqs_poly_clear(nqs_poly *poly) {
    free(poly->root1); free(poly->root2); free(poly->increments);
    for (uint32_t j = 0; j < NQS_MAX_A; ++j) mpz_clear(poly->terms[j]);
    mpz_clears(poly->a, poly->b, poly->c, poly->tmp, poly->quotient, NULL);
}

static int coefficient(nqs_context *ctx, nqs_poly *poly) {
    mpz_mul(poly->c, poly->b, poly->b);
    mpz_sub(poly->c, poly->c, ctx->kn);
    if (!mpz_divisible_p(poly->c, poly->a)) return 0;
    mpz_divexact(poly->c, poly->c, poly->a);
    if (poly->q2) {
        if (!mpz_divisible_ui_p(poly->c, 4)) return 0;
        mpz_divexact_ui(poly->c, poly->c, 4);
    }
    return 1;
}

static uint32_t nearest_up_to(nqs_base *base, uint32_t wanted, uint32_t end) {
    uint32_t low = 1, high = end - 1;
    if (wanted <= base->prime[low]) return low;
    if (wanted >= base->prime[high]) return high;
    while (low < high) {
        uint32_t middle = low + (high - low) / 2;
        if (base->prime[middle] < wanted) low = middle + 1;
        else high = middle;
    }
    if (low > 1 && wanted - base->prime[low - 1] < base->prime[low] - wanted)
        --low;
    return low;
}

static uint32_t nearest(nqs_base *base, uint32_t wanted) {
    return nearest_up_to(base, wanted, base->medium);
}

static int used(nqs_poly *poly, uint32_t index) {
    for (uint32_t j = 0; j < poly->factors; ++j)
        if (poly->indices[j] == index) return 1;
    return 0;
}

static int fallback_a(nqs_context *ctx, nqs_poly *poly, uint64_t *random,
                        uint32_t low, uint32_t high) {
    /* A narrow base or changed interval can leave no suitable last prime
     * after the usual 1000..4000 pool. Choose the final two jointly instead.
     * Smaller odd FB primes are mathematically valid: exceptional p|A are
     * always trial-divided explicitly, including those in the SPV range. */
    uint32_t wanted_count = (uint32_t)(mpz_sizeinbase(ctx->target_a, 2) + 5) / 11;
    if (wanted_count < 3) wanted_count = 3;
    if (wanted_count > NQS_MAX_A) return 0;
    for (uint32_t attempt = 0; attempt < 4096; ++attempt) {
        if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 0;
        mpz_set_ui(poly->a, 1); poly->factors = 0;
        for (uint32_t tries = 0; poly->factors + 2 < wanted_count && tries < 128; ++tries) {
            uint32_t i = low + (uint32_t)(nqs_random(random) % (high - low));
            if (used(poly, i) || !ctx->base.sqrt[i]) continue;
            poly->indices[poly->factors++] = i;
            mpz_mul_ui(poly->a, poly->a, ctx->base.prime[i]);
        }
        if (poly->factors + 2 != wanted_count) continue;
        mpz_fdiv_q(poly->quotient, ctx->target_a, poly->a);
        mpz_sqrt(poly->tmp, poly->quotient);
        if (!mpz_fits_ulong_p(poly->tmp) || mpz_cmp_ui(poly->tmp, 3) < 0) continue;
        uint32_t i = nearest(&ctx->base, (uint32_t)mpz_get_ui(poly->tmp));
        while (i + 1 < ctx->base.medium && (used(poly, i) || !ctx->base.sqrt[i])) ++i;
        if (used(poly, i) || !ctx->base.sqrt[i]) continue;
        poly->indices[poly->factors++] = i;
        mpz_mul_ui(poly->a, poly->a, ctx->base.prime[i]);
        mpz_fdiv_q(poly->quotient, ctx->target_a, poly->a);
        if (!mpz_fits_ulong_p(poly->quotient)) continue;
        i = nearest(&ctx->base, (uint32_t)mpz_get_ui(poly->quotient));
        while (i + 1 < ctx->base.medium && (used(poly, i) || !ctx->base.sqrt[i])) ++i;
        if (used(poly, i) || !ctx->base.sqrt[i]) continue;
        poly->indices[poly->factors++] = i;
        mpz_mul_ui(poly->a, poly->a, ctx->base.prime[i]);
        mpz_sub(poly->tmp, poly->a, ctx->target_a); mpz_abs(poly->tmp, poly->tmp);
        mpz_mul_ui(poly->tmp, poly->tmp, 4);
        if (mpz_cmp(poly->tmp, ctx->target_a) < 0) return 1;
    }
    return 0;
}

#if NQS_NEON
static void filter_split_groups(nqs_poly *poly, uint32_t first, uint32_t end) {
    /* Common modular translation preserves validity and distinctness through
     * every Gray step and block coordinate. Validate once per family. */
    for (uint32_t i = first; i + 8 <= end && i < 16384; i += 8) {
        uint64_t bit = UINT64_C(1) << ((i >> 3) & 63);
        if (!(poly->split_groups[i >> 9] & bit)) continue;
        for (uint32_t lane = 0; lane < 8; ++lane) {
            uint32_t a = poly->root1[i + lane], b = poly->root2[i + lane];
            if (a == NQS_NONE || b == NQS_NONE || a == b) {
                poly->split_groups[i >> 9] &= ~bit;
                break;
            }
        }
    }
}
#endif

static void gmp_family_roots(nqs_base *base, nqs_poly *poly) {
    for (uint32_t i = 0; i < base->count; ++i) {
        uint32_t p = base->prime[i];
        uint32_t a = (uint32_t)mpz_fdiv_ui(poly->a, p);
        if (p == 2 || !a) {
            poly->root1[i] = poly->root2[i] = NQS_NONE;
            if (i >= base->medium) poly->defer_large = 0;
            continue;
        }
        uint32_t inverse = family_inverse(a, p);
        if (poly->q2) inverse = (uint32_t)((uint64_t)inverse * ((p + 1) / 2) % p);
        uint32_t b = (uint32_t)mpz_fdiv_ui(poly->b, p), root = base->sqrt[i];
        poly->root1[i] = (uint32_t)((uint64_t)(root + p - b) * inverse % p);
        poly->root2[i] = (uint32_t)((uint64_t)(p - root + p - b) * inverse % p);
        if (i >= base->medium && poly->root1[i] == poly->root2[i])
            poly->defer_large = 0;
        for (uint32_t j = 0; j < NQS_GRAY_INCREMENT_ROWS(poly); ++j)
            poly->increments[(size_t)j * base->count + i] =
                (uint32_t)((uint64_t)mpz_fdiv_ui(poly->terms[j], p) * inverse % p);
    }
}

static void word_family_roots(nqs_base *base, nqs_poly *poly,
                                const nqs_words *words) {
    for (uint32_t i = 0; i < base->count; ++i) {
        uint32_t p = base->prime[i];
        const nqs_word_modulus *modulus = base->word_moduli + i;
        uint32_t a = word_remainder(words[0], p, modulus);
        if (p == 2 || !a) {
            poly->root1[i] = poly->root2[i] = NQS_NONE;
            if (i >= base->medium) poly->defer_large = 0;
            continue;
        }
        uint32_t inverse = family_inverse(a, p);
        if (poly->q2)
            inverse = word_remainder64((uint64_t)inverse * ((p + 1) / 2), p, modulus);
        uint32_t b = word_remainder(words[1], p, modulus), root = base->sqrt[i];
        /* Setup bounds p <= 2,000,000: these differences are <= 2*p,
         * and their products fit u64. The cast precedes multiplication. */
        poly->root1[i] = word_remainder64((uint64_t)(root + p - b) * inverse, p, modulus);
        poly->root2[i] = word_remainder64((uint64_t)(p - root + p - b) * inverse, p, modulus);
        if (i >= base->medium && poly->root1[i] == poly->root2[i])
            poly->defer_large = 0;
        for (uint32_t j = 0; j < NQS_GRAY_INCREMENT_ROWS(poly); ++j) {
            uint32_t term = word_remainder(words[j + 2], p, modulus);
            poly->increments[(size_t)j * base->count + i] =
                word_remainder64((uint64_t)term * inverse, p, modulus);
        }
    }
}

/* Keep the admitted two-word loop separate: smaller families need no
 * third-word branch or export, and retain their original arithmetic path. */
static void wide_family_roots(nqs_base *base, nqs_poly *poly,
                                const nqs_words *words, const uint64_t *top) {
    for (uint32_t i = 0; i < base->count; ++i) {
        uint32_t p = base->prime[i];
        const nqs_word_modulus *modulus = base->word_moduli + i;
        uint32_t a = wide_remainder(words[0], top[0], p, modulus);
        if (p == 2 || !a) {
            poly->root1[i] = poly->root2[i] = NQS_NONE;
            if (i >= base->medium) poly->defer_large = 0;
            continue;
        }
        uint32_t inverse = family_inverse(a, p);
        if (poly->q2)
            inverse = word_remainder64((uint64_t)inverse * ((p + 1) / 2), p, modulus);
        uint32_t b = wide_remainder(words[1], top[1], p, modulus), root = base->sqrt[i];
        /* Setup bounds p <= 2,000,000: these differences are <= 2*p,
         * and their products fit u64. The cast precedes multiplication. */
        poly->root1[i] = word_remainder64((uint64_t)(root + p - b) * inverse, p, modulus);
        poly->root2[i] = word_remainder64((uint64_t)(p - root + p - b) * inverse, p, modulus);
        if (i >= base->medium && poly->root1[i] == poly->root2[i])
            poly->defer_large = 0;
        for (uint32_t j = 0; j < NQS_GRAY_INCREMENT_ROWS(poly); ++j) {
            uint32_t term = wide_remainder(words[j + 2], top[j + 2], p, modulus);
            poly->increments[(size_t)j * base->count + i] =
                word_remainder64((uint64_t)term * inverse, p, modulus);
        }
    }
}

int nqs_poly_family(nqs_context *ctx, nqs_poly *poly, uint64_t family) {
    nqs_base *base = &ctx->base;
    uint64_t random = ctx->config.seed ^ (family * UINT64_C(0xd1342543de82ef95));
    uint32_t low = nearest(base, 1000), high = nearest(base, 4000);
    if (high <= low) return 0;
    uint32_t final_end = base->medium;
    if (NQS_A_POOL_SIZE) {
        final_end = NQS_A_POOL_SIZE < base->medium
                    ? NQS_A_POOL_SIZE : base->medium;
        high = final_end - 1;
        if (high <= low) {
            final_end = base->medium;
            high = nearest(base, 4000);
        }
    }
    /* A positive pool size changes numerical discovery explicitly. Both
     * random and nearest-final primes stay in the medium base, so p|A
     * remains in the existing explicitly divided exceptional class. */
    /* Select the final prime nearest the exact quotient. Retrying has a finite bound and observes
     * cancellation. Search arithmetic does not use floating-point roots. */
    int found = 0;
    for (uint32_t attempt = 0; attempt < 4096 && !found; ++attempt) {
        if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 0;
        mpz_set_ui(poly->a, 1);
        poly->factors = 0;
        while (poly->factors < NQS_MAX_A - 1) {
            if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 0;
            uint32_t index = low + (uint32_t)(nqs_random(&random) % (high - low));
            if (used(poly, index) || !base->sqrt[index]) continue;
            mpz_set(poly->tmp, poly->a);
            mpz_mul_ui(poly->tmp, poly->tmp, base->prime[index]);
            mpz_fdiv_q(poly->quotient, ctx->target_a, poly->tmp);
            if (mpz_cmp_ui(poly->quotient, 1000) < 0) break;
            mpz_set(poly->a, poly->tmp);
            poly->indices[poly->factors++] = index;
            if (mpz_cmp_ui(poly->quotient, 32000) < 0) break;
        }
        if (poly->factors < 2 || poly->factors >= NQS_MAX_A - 1) continue;
        mpz_fdiv_q(poly->quotient, ctx->target_a, poly->a);
        if (!mpz_fits_ulong_p(poly->quotient)) continue;
        uint32_t index = nearest_up_to(
            base, (uint32_t)mpz_get_ui(poly->quotient), final_end);
        while (index + 1 < final_end && (used(poly, index) || !base->sqrt[index]))
            ++index;
        if (used(poly, index) || !base->sqrt[index]) continue;
        mpz_mul_ui(poly->a, poly->a, base->prime[index]);
        poly->indices[poly->factors++] = index;
        mpz_sub(poly->tmp, poly->a, ctx->target_a);
        mpz_abs(poly->tmp, poly->tmp);
        mpz_mul_ui(poly->tmp, poly->tmp, 4);
        found = mpz_cmp(poly->tmp, ctx->target_a) < 0;
    }
    /* An exhausted tuned pool retains the original finite exact fallback,
     * including its original prime range and final-prime search. */
    if (!found && !fallback_a(ctx, poly, &random, low, nearest(base, 4000)))
        return 0;

#if NQS_ACTIVE_GRAY_ROWS
    /* Gray states satisfy next<2^(factors-1), hence ctz(next)<=factors-2.
     * The last CRT term contributes to the initial B but never changes.
     * No row pointer survives this family boundary; all live rows/valid
     * columns are registered again before any polynomial can consume them. */
    if (!reserve_gray_rows(poly, base->count, NQS_GRAY_INCREMENT_ROWS(poly))) {
        nqs_fail(ctx, "native Gray table allocation or contract failed");
        return 0;
    }
#endif
    poly->q2 = ctx->q2;
    poly->gray = 0;
    poly->large_pending = 0;
    /* Root registration clears this if any large-prime pair is invalid or
     * repeated. Common Gray/block translations preserve that family class. */
    poly->defer_large = base->count > base->medium
                        && base->prime[base->count - 1] <= 2000000;
    mpz_set_ui(poly->b, 0);
    for (uint32_t j = 0; j < poly->factors; ++j) {
        uint32_t i = poly->indices[j], p = base->prime[i];
        mpz_divexact_ui(poly->quotient, poly->a, p);
        uint32_t inverse = family_inverse((uint32_t)mpz_fdiv_ui(poly->quotient, p), p);
        uint32_t gamma = (uint32_t)((uint64_t)inverse * base->sqrt[i] % p);
        if (gamma > p / 2) gamma = p - gamma;
        mpz_mul_ui(poly->terms[j], poly->quotient, gamma);
        mpz_add(poly->b, poly->b, poly->terms[j]);
        mpz_mul_2exp(poly->terms[j], poly->terms[j], 1);
    }
    if (poly->q2 && mpz_even_p(poly->b)) mpz_add(poly->b, poly->b, poly->a);
    if (!coefficient(ctx, poly)) return 0;

    /* Export once per family. Larger registered inputs can exceed128bits;
     * a checked optional third limb precedes the exact GMP fallback. */
    nqs_words words[NQS_MAX_A + 2];
    uint64_t top[NQS_MAX_A + 2];
    int wide_roots = 0;
    int word_roots = NQS_WORD_ROOTS && base->word_moduli && !ctx->debug_word_fallback;
    if (word_roots) {
        word_roots = export_words(poly->a, words) && export_words(poly->b, words + 1);
        for (uint32_t j = 0; j < poly->factors && word_roots; ++j)
            word_roots = export_words(poly->terms[j], words + j + 2);
        if (!word_roots && NQS_WIDE_WORD_ROOTS) {
            word_roots = export_wide_words(poly->a, words, top)
                         && export_wide_words(poly->b, words + 1, top + 1);
            for (uint32_t j = 0; j < poly->factors && word_roots; ++j)
                word_roots = export_wide_words(poly->terms[j], words + j + 2, top + j + 2);
            wide_roots = word_roots;
        }
    }
    if (wide_roots) wide_family_roots(base, poly, words, top);
    else if (word_roots) word_family_roots(base, poly, words);
    else gmp_family_roots(base, poly);
    if (ctx->debug_word_observer)
        atomic_fetch_add_explicit(word_roots ? &ctx->word_families : &ctx->gmp_families,
                                  1, memory_order_relaxed);
#if NQS_NEON
    if (NQS_SMALL_SPLIT_SINK || NQS_MEDIUM_SPLIT_SINK) {
        memcpy(poly->split_groups, base->split_groups, sizeof(poly->split_groups));
        if (NQS_SMALL_SPLIT_SINK)
            filter_split_groups(poly, (base->small + 7) & ~7U, base->trial);
        if (NQS_MEDIUM_SPLIT_SINK)
            filter_split_groups(poly, base->trial, base->medium);
    }
#endif
    return 1;
}

#if NQS_MEDIUM_GRAY_VECTOR && NQS_NEON
#include <arm_neon.h>
#if NQS_MEDIUM_GRAY_TRACE
#include <stdio.h>
#endif
static inline void advance_medium_quartet(nqs_context *ctx, nqs_poly *poly,
                                           uint32_t i, const uint32_t *row,
                                           uint32_t subtract) {
    uint32x4_t primes = vld1q_u32(ctx->base.prime + i);
    uint32x4_t first = vld1q_u32(poly->root1 + i);
    uint32x4_t second = vld1q_u32(poly->root2 + i);
    uint32x4_t delta = vld1q_u32(row + i);
    if (!subtract) delta = vsubq_u32(primes, delta);
    /* Registered valid groups have r,d<p<32768. Complemented zero uses p;
     * all sums are <=65533, and one subtraction gives canonical residues. */
    first = vaddq_u32(first, delta);
    second = vaddq_u32(second, delta);
    first = vsubq_u32(first, vandq_u32(vcgeq_u32(first, primes), primes));
    second = vsubq_u32(second, vandq_u32(vcgeq_u32(second, primes), primes));
    vst1q_u32(poly->root1 + i, first);
    vst1q_u32(poly->root2 + i, second);
}

static inline void advance_root_scalar(nqs_context *ctx, nqs_poly *poly,
                                        uint32_t i, const uint32_t *row,
                                        uint32_t subtract) {
    if (poly->root1[i] == NQS_NONE) return;
    uint32_t p = ctx->base.prime[i], delta = row[i];
    if (!subtract && delta) delta = p - delta;
    uint64_t first = (uint64_t)poly->root1[i] + delta;
    uint64_t second = (uint64_t)poly->root2[i] + delta;
    poly->root1[i] = (uint32_t)(first >= p ? first - p : first);
    poly->root2[i] = (uint32_t)(second >= p ? second - p : second);
}

static inline void advance_registered_group(nqs_context *ctx, nqs_poly *poly,
                                             uint32_t i, const uint32_t *row,
                                             uint32_t subtract) {
    if (i < 16384
        && (poly->split_groups[i >> 9] & (UINT64_C(1) << ((i >> 3) & 63)))) {
#if NQS_MEDIUM_GRAY_TRACE
        static _Thread_local uint32_t traced;
        if (!traced) {
            traced = 1;
            fprintf(stderr, "NQS_MEDIUM_GRAY_VECTOR executed\n");
        }
#endif
        advance_medium_quartet(ctx, poly, i, row, subtract);
        advance_medium_quartet(ctx, poly, i + 4, row, subtract);
    } else {
        for (uint32_t lane = 0; lane < 8; ++lane)
            advance_root_scalar(ctx, poly, i + lane, row, subtract);
    }
}

static void advance_medium_roots(nqs_context *ctx, nqs_poly *poly,
                                  uint32_t changed, uint32_t subtract,
                                  uint32_t limit) {
    const uint32_t *row = poly->increments + (size_t)changed * ctx->base.count;
    uint32_t i = 0, trial = ctx->base.trial;
    for (; i < ctx->base.small && i < limit; ++i)
        advance_root_scalar(ctx, poly, i, row, subtract);
    for (; i < trial && (i & 7); ++i)
        advance_root_scalar(ctx, poly, i, row, subtract);
    for (; i + 8 <= trial; i += 8)
        advance_registered_group(ctx, poly, i, row, subtract);
    for (; i < trial; ++i)
        advance_root_scalar(ctx, poly, i, row, subtract);
    /* Mask bits name floor(i/8), but medium groups are anchored at trial,
     * which need not be aligned. Mirror registration and family validation;
     * an aligned group using that bit can contain an unchecked p|A lane. */
    for (; i + 8 <= limit; i += 8)
        advance_registered_group(ctx, poly, i, row, subtract);
    for (; i < limit; ++i)
        advance_root_scalar(ctx, poly, i, row, subtract);
}
#endif

static int advance_polynomial(nqs_context *ctx, nqs_poly *poly, uint32_t limit) {
    uint32_t next = poly->gray + 1;
    if (next >= (1U << (poly->factors - 1))) return 0;
    uint32_t changed = (uint32_t)__builtin_ctz(next);
    uint32_t gray = next ^ (next >> 1), subtract = (gray >> changed) & 1;
    if (subtract) mpz_sub(poly->b, poly->b, poly->terms[changed]);
    else mpz_add(poly->b, poly->b, poly->terms[changed]);
    /* B is intentionally uncentered. No implicit B mod A transformation
     * occurs; the exact Gray delta therefore advances the very same x roots.
     * Q2 adds even terms and preserves B's odd parity without a correction. */
#if NQS_MEDIUM_GRAY_VECTOR && NQS_NEON
    if (limit == ctx->base.medium)
        advance_medium_roots(ctx, poly, changed, subtract, limit);
    else
#endif
    for (uint32_t i = 0; i < limit; ++i) {
        if (poly->root1[i] == NQS_NONE) continue;
        uint32_t p = ctx->base.prime[i];
        uint32_t d = poly->increments[(size_t)changed * ctx->base.count + i];
        if (!subtract && d) d = p - d;
        /* All FB primes are <=2,000,000. Wider addition also makes the
         * invariant independent of a future increase in that setup bound. */
        uint64_t r1 = (uint64_t)poly->root1[i] + d;
        uint64_t r2 = (uint64_t)poly->root2[i] + d;
        poly->root1[i] = (uint32_t)(r1 >= p ? r1 - p : r1);
        poly->root2[i] = (uint32_t)(r2 >= p ? r2 - p : r2);
    }
    poly->gray = next;
    if (!coefficient(ctx, poly)) {
        nqs_fail(ctx, "native Gray polynomial lost its exact coefficient identity");
        return 0;
    }
    if (limit < ctx->base.count) {
        poly->large_pending = changed + 1;
        poly->large_subtract = subtract;
    }
    return 1;
}

int nqs_poly_next(nqs_context *ctx, nqs_poly *poly) {
    return advance_polynomial(ctx, poly, ctx->base.count);
}

int nqs_worker_next(nqs_worker *w) {
    nqs_context *ctx = w->ctx;
    if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
        || atomic_load_explicit(&ctx->collection_done, memory_order_relaxed)) return 0;
    if (w->poly.large_pending) {
        nqs_fail(ctx, "native polynomial advanced with unconsumed large roots");
        return 0;
    }
    /* Preparation consumes this delta only after the next numerical ticket
     * is reserved. Cancelled/unused private state is discarded, never resumed. */
    uint32_t limit = w->global_hits && w->poly.defer_large
                     ? ctx->base.medium : ctx->base.count;
    return advance_polynomial(ctx, &w->poly, limit);
}

int nqs_debug_polynomial(nqs_context *ctx, uint64_t family, uint32_t gray,
                         char *a, char *b, char *c, size_t capacity,
                         uint32_t *roots, size_t root_count) {
    if (!ctx || ctx->started || !ctx->base.block_shift
        || !a || !b || !c || capacity < 192 || !roots
        || root_count != (size_t)ctx->base.count * 2 || gray > (1U << 19)) return 0;
    nqs_poly poly;
    int ok = nqs_poly_init(&poly, ctx->base.count);
    if (ok) ok = nqs_poly_family(ctx, &poly, family);
    while (ok && poly.gray < gray) ok = nqs_poly_next(ctx, &poly);
    if (ok) {
        mpz_get_str(a, 10, poly.a); mpz_get_str(b, 10, poly.b); mpz_get_str(c, 10, poly.c);
        for (uint32_t i = 0; i < ctx->base.count; ++i) {
            roots[2 * i] = poly.root1[i]; roots[2 * i + 1] = poly.root2[i];
        }
    }
    nqs_poly_clear(&poly);
    return ok;
}
