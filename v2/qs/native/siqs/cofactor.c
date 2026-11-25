#include "internal.h"
#if NQS_CAPTURE_COFACTORS
#include <inttypes.h>
#include <stdio.h>
static _Atomic uint32_t capture_serial;
#define NQS_COFACTOR_CAPTURE_LIMIT 4096U
#endif

static uint64_t gcd64(uint64_t a, uint64_t b) {
    while (b) { uint64_t r = a % b; a = b; b = r; }
    return a;
}

static uint64_t multiply(uint64_t a, uint64_t b, uint64_t n) {
    /* MR starts with bases%n and1; rho starts with normalized residues and
     * multiplies differences<n. Reduction preserves a,b<n at every caller.
     * For n<=UINT32_MAX, (n-1)^2<2^64, so the u64 product is exact. */
    if (n <= UINT32_MAX) return a * b % n;
    return (uint64_t)((__uint128_t)a * b % n);
}

static uint64_t add_mod(uint64_t a, uint64_t b, uint64_t n) {
    /* With a,b<n, the nonreducing branch has a+b<n and cannot overflow.
     * The reducing branch subtracts n-b before addition could wrap. */
    return a >= n - b ? a - (n - b) : a + b;
}

typedef struct {
    uint64_t n, negative_inverse, r2, one;
    uint32_t montgomery;
} reducer;

static reducer reduction(uint64_t n, uint32_t allow_montgomery) {
    reducer mod = {.n = n, .one = 1};
    if (!allow_montgomery || !(n & 1) || n <= UINT32_MAX
        || n >= (UINT64_C(1) << 63)) return mod;
    /* Newton doubles the valid inverse bits six times, from modulo2 to
     * modulo2^64. Unsigned wrap here intentionally computes in that ring. */
    uint64_t inverse = 1;
    for (uint32_t j = 0; j < 6; ++j) inverse *= 2 - n * inverse;
    mod.negative_inverse = 0 - inverse;
    mod.one = UINT64_MAX % n + 1;
    if (mod.one == n) mod.one = 0;
    mod.r2 = (uint64_t)((__uint128_t)mod.one * mod.one % n);
    mod.montgomery = 1;
    return mod;
}

static uint64_t reduced_product(uint64_t a, uint64_t b, const reducer *mod) {
    if (!mod->montgomery) return multiply(a, b, mod->n);
    /* Encoded operands are <n. T<n² and m<2^64 give
     * T+m*n<n²+2^64*n<3*2^126<2^128 for n<2^63. Its low word is zero,
     * so the exact high word is <2n<2^64; one subtraction normalizes it.
     * The low-word product intentionally wraps modulo2^64. */
    __uint128_t product = (__uint128_t)a * b;
    uint64_t m = (uint64_t)product * mod->negative_inverse;
    uint64_t value = (uint64_t)((product + (__uint128_t)m * mod->n) >> 64);
    return value >= mod->n ? value - mod->n : value;
}

static uint64_t encoded(uint64_t value, const reducer *mod) {
    return mod->montgomery ? reduced_product(value, mod->r2, mod) : value;
}

int nqs_debug_modular64(uint64_t a, uint64_t b, uint64_t n,
                        uint32_t operation, uint64_t *result) {
    if (!result || n < 2 || a >= n || b >= n || operation > 1) return 0;
    reducer mod = reduction(n, 1);
    if (operation) *result = add_mod(a, b, n);
    else {
        uint64_t value = reduced_product(encoded(a, &mod), encoded(b, &mod), &mod);
        *result = mod.montgomery ? reduced_product(value, 1, &mod) : value;
    }
    return 1;
}

int nqs_debug_montgomery64(uint64_t a, uint64_t b, uint64_t n,
                            uint64_t *values, size_t length) {
    if (!values || length != 7 || n < 2 || a >= n || b >= n) return 0;
    reducer mod = reduction(n, 1);
    if (!mod.montgomery) return 0;
    values[0] = mod.one; values[1] = mod.r2; values[2] = mod.negative_inverse;
    values[3] = encoded(a, &mod); values[4] = encoded(b, &mod);
    values[5] = reduced_product(values[3], values[4], &mod);
    values[6] = reduced_product(values[5], 1, &mod);
    return 1;
}

static uint64_t power(uint64_t a, uint64_t b, const reducer *mod) {
    uint64_t r = mod->one;
    a = encoded(a, mod);
    while (b) {
        if (b & 1) r = reduced_product(r, a, mod);
        a = reduced_product(a, a, mod);
        b >>= 1;
    }
    return r;
}

int nqs_prime64(uint64_t n) {
    /* This seven-base Miller-Rabin set is deterministic throughout u64. */
    static const uint64_t bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    if (n < 2) return 0;
    static const uint32_t small[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (uint32_t j = 0; j < sizeof(small) / sizeof(*small); ++j)
        if (n % small[j] == 0) return n == small[j];
    uint64_t d = n - 1;
    uint32_t s = (uint32_t)__builtin_ctzll(d);
    d >>= s;
    reducer mod = reduction(n, 1);
    uint64_t minus_one = n - mod.one;
    for (uint32_t j = 0; j < sizeof(bases) / sizeof(*bases); ++j) {
        uint64_t a = bases[j] % n;
        if (!a) continue;
        uint64_t x = power(a, d, &mod);
        if (x == mod.one || x == minus_one) continue;
        uint32_t r = 1;
        for (; r < s; ++r) {
            x = reduced_product(x, x, &mod);
            if (x == minus_one) break;
        }
        if (r == s) return 0;
    }
    return 1;
}

#if NQS_DLP_BASE2_REJECT
int nqs_dlp_base2_prp(uint64_t n) {
    /* Early oversized-residue rejection only; this never certifies a prime. */
    static const uint64_t bases[] = {2};
    if (n < 2) return 0;
    static const uint32_t small[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (uint32_t j = 0; j < sizeof(small) / sizeof(*small); ++j)
        if (n % small[j] == 0) return n == small[j];
    uint64_t d = n - 1;
    uint32_t s = (uint32_t)__builtin_ctzll(d);
    d >>= s;
    reducer mod = reduction(n, 1);
    uint64_t minus_one = n - mod.one;
    for (uint32_t j = 0; j < sizeof(bases) / sizeof(*bases); ++j) {
        uint64_t a = bases[j] % n;
        if (!a) continue;
        uint64_t x = power(a, d, &mod);
        if (x == mod.one || x == minus_one) continue;
        uint32_t r = 1;
        for (; r < s; ++r) {
            x = reduced_product(x, x, &mod);
            if (x == minus_one) break;
        }
        if (r == s) return 0;
    }
    return 1;
}
#endif

static uint64_t split(uint64_t n, uint64_t *random, const _Atomic unsigned *stop,
                       uint32_t allow_montgomery, uint64_t *steps) {
    if (steps) *steps = 0;
    if (!(n & 1)) return 2;
    reducer mod = reduction(n, allow_montgomery);
    uint64_t total = 0;
    /* Bounded Brent rho is a starting native splitter. SQUFOF/tiny ECM and
     * batched cofactorization remain reference techniques to investigate. */
    for (uint32_t attempt = 0; attempt < 4; ++attempt) {
        uint64_t y = nqs_random(random) % (n - 1) + 1;
        uint64_t c = nqs_random(random) % (n - 1) + 1;
        y = encoded(y, &mod); c = encoded(c, &mod);
        uint64_t g = 1, r = 1, x = 0, saved = y;
        uint32_t work = 0;
        while (g == 1 && work < 8192) {
            x = y;
            for (uint64_t i = 0; i < r; ++i) {
                y = add_mod(reduced_product(y, y, &mod), c, n);
                ++work;
            }
            for (uint64_t k = 0; k < r && g == 1; k += 32) {
                saved = y;
                uint64_t product = mod.one, limit = r - k < 32 ? r - k : 32;
                for (uint64_t i = 0; i < limit; ++i) {
                    y = add_mod(reduced_product(y, y, &mod), c, n);
                    product = reduced_product(product, x > y ? x - y : y - x, &mod);
                    ++work;
                }
                g = gcd64(product, n);
                if (atomic_load_explicit(stop, memory_order_relaxed)) {
                    if (steps) *steps = total + work;
                    return 0;
                }
            }
            r <<= 1;
        }
        uint32_t recovery = 0;
        if (g == n) {
            for (; recovery < 256 && g == n; ++recovery) {
                saved = add_mod(reduced_product(saved, saved, &mod), c, n);
                uint64_t candidate = gcd64(x > saved ? x - saved : saved - x, n);
                if (candidate > 1) g = candidate;
            }
        }
        /* Multiplication by the unit2^64 preserves each difference/product
         * gcd, even when canonical encoded differences change sign. Thus
         * rho's gcd decisions, work, retries, PRNG state and divisor agree. */
        total += work + recovery;
        if (steps) *steps = total;
        if (g > 1 && g < n) return g;
    }
    return 0;
}

#include "generated_ecm.h"

uint64_t nqs_split64(uint64_t n, uint64_t *random, const _Atomic unsigned *stop) {
#if NQS_WORD_ECM
    /* Fixed curves do not consume the rho PRNG. Misses retain its original
     * seed and finite work; all callers keep deterministic primality/LP checks. */
    uint64_t divisor = nqs_word_ecm(n, stop);
    if (atomic_load_explicit(stop, memory_order_relaxed)) return 0;
    if (divisor) return divisor;
#endif
#if NQS_CAPTURE_COFACTORS
    uint64_t before = *random, steps = 0;
    uint64_t result = split(n, random, stop, 1, &steps);
    /* This process-wide recorder never changes the search allowance. Its
     * saturated index emits one exhaustion marker, then stops recording. */
    uint32_t serial = atomic_load_explicit(&capture_serial, memory_order_relaxed);
    while (serial <= NQS_COFACTOR_CAPTURE_LIMIT
           && !atomic_compare_exchange_weak_explicit(&capture_serial, &serial,
                serial + 1, memory_order_relaxed, memory_order_relaxed)) {}
    if (serial < NQS_COFACTOR_CAPTURE_LIMIT)
        fprintf(stderr, "NQS_COFACTOR_SAMPLE [%" PRIu64 ",%" PRIu64
                ",%" PRIu64 ",%" PRIu64 ",%" PRIu64 ",%u]\n",
                n, before, result, *random, steps,
                atomic_load_explicit(stop, memory_order_relaxed));
    else if (serial == NQS_COFACTOR_CAPTURE_LIMIT)
        fprintf(stderr, "NQS_COFACTOR_TRUNCATED\n");
    return result;
#else
    return split(n, random, stop, 1, NULL);
#endif
}

uint64_t nqs_split64_workspace(uint64_t n, uint64_t *random,
                                const _Atomic unsigned *stop,
                                nqs_ecm_workspace *workspace) {
#if NQS_GENERATED_WORD_ECM
    ++workspace->totals[0];
    if (generated_eligible(n)) ++workspace->totals[1];
    nqs_generated_work work = {.n = n, .stop = stop, .scratch = workspace,
                               .curves = NQS_GENERATED_WORD_CURVES};
    uint64_t divisor = generated_execute(&work);
    if (work.stopped || atomic_load_explicit(stop, memory_order_relaxed)) {
        ++workspace->totals[4];
        return 0;
    }
    if (divisor) { ++workspace->totals[2]; return divisor; }
    ++workspace->totals[3];
    return split(n, random, stop, 1, NULL);
#else
    (void)workspace;
    return nqs_split64(n, random, stop);
#endif
}

int nqs_debug_generated_split64(uint64_t n, uint64_t seed, uint32_t stopped,
                                uint64_t *values, size_t length) {
    if (!values || length != 3 || n < 4 || stopped > 1) return 0;
    _Atomic unsigned stop = stopped;
    nqs_ecm_workspace workspace = {0};
    values[0] = nqs_split64_workspace(n, &seed, &stop, &workspace);
    values[1] = seed;
    values[2] = NQS_GENERATED_WORD_ECM;
    return 1;
}

int nqs_debug_generated_counts(nqs_context *ctx, uint64_t *values, size_t length) {
    if (!ctx || !values || length != 6) return 0;
    for (size_t j = 0; j < length; ++j) values[j] = 0;
#if NQS_GENERATED_WORD_ECM
    for (unsigned j = 0; j < 5; ++j)
        values[j] = atomic_load_explicit(ctx->generated_cofactors + j, memory_order_relaxed);
    values[5] = sizeof(nqs_ecm_workspace);
#endif
    return 1;
}

int nqs_debug_split_equivalence(uint64_t n, uint64_t seed, uint32_t stopped,
                                uint64_t *values, size_t length) {
    if (!values || length != 7 || n < 3 || stopped > 1) return 0;
    _Atomic unsigned stop = stopped;
    uint64_t canonical_random = seed, montgomery_random = seed;
    values[0] = split(n, &canonical_random, &stop, 0, values + 4);
    values[1] = split(n, &montgomery_random, &stop, 1, values + 5);
    values[2] = canonical_random; values[3] = montgomery_random;
    values[6] = reduction(n, 1).montgomery;
    return 1;
}

int nqs_debug_split_selected(uint64_t n, uint64_t seed, uint32_t stopped,
                              uint64_t *values, size_t length) {
    if (!values || length != 3 || n < 4 || stopped > 1) return 0;
    _Atomic unsigned stop = stopped;
    values[0] = nqs_split64(n, &seed, &stop);
    values[1] = seed;
    values[2] = NQS_WORD_ECM;
    return 1;
}
