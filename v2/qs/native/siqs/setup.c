/* A separate native SIQS search. No external factorer is linked or invoked.
 * All retained search state belongs to Factor. */
#include "internal.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(unsigned long) == sizeof(uint64_t),
               "native SIQS requires 64-bit GMP unsigned-long arguments");

uint32_t nqs_abi(void) { return 1; }

uint32_t nqs_odd_inverse32(uint32_t odd) {
    /* Newton doubles correct low bits from one to32. Unsigned products
     * deliberately take place in Z/(2^32); callers register odd moduli. */
    uint32_t inverse = 1;
    for (uint32_t step = 0; step < 5; ++step) inverse *= 2U - odd * inverse;
    return inverse;
}

uint64_t nqs_random(uint64_t *state) {
    uint64_t z = (*state += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

uint32_t nqs_pow32(uint32_t a, uint32_t b, uint32_t p) {
    uint64_t result = 1, value = a;
    while (b) {
        if (b & 1) result = result * value % p;
        value = value * value % p;
        b >>= 1;
    }
    return (uint32_t)result;
}

/* Euler's criterion rejects nonresidues. Prime p = 3 mod 4 has a
 * single-exponent square root. Tonelli-Shanks treats the remaining
 * odd primes by reducing the order in the 2-power subgroup. */
uint32_t nqs_sqrt32(uint32_t n, uint32_t p) {
    if (!n || p == 2) return n;
    if (nqs_pow32(n, (p - 1) / 2, p) != 1) return NQS_NONE;
    if (p % 4 == 3) return nqs_pow32(n, (p + 1) / 4, p);
    uint32_t q = p - 1, s = 0, z = 2;
    while (!(q & 1)) { q >>= 1; ++s; }
    while (nqs_pow32(z, (p - 1) / 2, p) == 1) ++z;
    uint32_t c = nqs_pow32(z, q, p), x = nqs_pow32(n, (q + 1) / 2, p);
    uint32_t t = nqs_pow32(n, q, p), m = s;
    while (t != 1) {
        uint32_t i = 1;
        uint64_t v = (uint64_t)t * t % p;
        while (v != 1 && i < m) { v = v * v % p; ++i; }
        if (i >= m) return NQS_NONE;
        uint32_t b = nqs_pow32(c, 1U << (m - i - 1), p);
        x = (uint32_t)((uint64_t)x * b % p);
        c = (uint32_t)((uint64_t)b * b % p);
        t = (uint32_t)((uint64_t)t * c % p);
        m = i;
    }
    return x;
}

static int prime32(uint32_t n) {
    if (n < 2) return 0;
    if (!(n & 1)) return n == 2;
    for (uint32_t p = 3; (uint64_t)p * p <= n; p += 2)
        if (n % p == 0) return 0;
    return 1;
}

static uint32_t choose_multiplier(nqs_context *ctx) {
    /* Knuth-Schroeppel ranking. Floating point ranks heuristics only; all
     * polynomial identities, roots, factorization and publication are exact. */
    double scores[256], best = 1e9;
    uint32_t winner = 1;
    for (uint32_t k = 1; k < 256; ++k) {
        int squarefree = 1;
        for (uint32_t q = 2; q * q <= k; ++q)
            if (k % (q * q) == 0) squarefree = 0;
        scores[k] = squarefree ? 0.5 * log(k) : 1e9;
        uint32_t m8 = (uint32_t)(k * mpz_fdiv_ui(ctx->n, 8) % 8);
        if (m8 == 1) scores[k] -= 2.625 * log(2.0);
        else if (m8 == 5) scores[k] -= log(2.0);
        else if (m8 & 1) scores[k] -= 0.5 * log(2.0);
    }
    for (uint32_t p = 3; p < 2000; p += 2) {
        if (!prime32(p)) continue;
        uint32_t n = (uint32_t)mpz_fdiv_ui(ctx->n, p);
        for (uint32_t k = 1; k < 256; ++k) {
            uint32_t v = n * k % p;
            if (!v || nqs_pow32(v, (p - 1) / 2, p) == 1)
                scores[k] -= (v ? 2 : 1) * log(p) / (p - 1);
        }
    }
    for (uint32_t k = 1; k < 256; ++k)
        if (scores[k] < best) { best = scores[k]; winner = k; }
    return winner;
}

#if NQS_NEON
static void register_split_groups(nqs_base *base, uint32_t first, uint32_t end) {
    /* Weights are immutable. Both group streams fit 2048 bits: there are
     * at most 16384 distinct primes below 32768 (2 plus 16383 odd values). */
    for (uint32_t i = first; i + 8 <= end && i < 16384; i += 8) {
        uint32_t lane = 1;
        while (lane < 8 && base->logp[i + lane] == base->logp[i]) ++lane;
        if (lane == 8)
            base->split_groups[i >> 9] |= UINT64_C(1) << ((i >> 3) & 63);
    }
}
#endif

/* Build the factor base from primes for which the multiplied input
 * has a square root. These roots become the congruence classes used
 * by the polynomial sieve. */
int nqs_setup(nqs_context *ctx) {
    nqs_base *base = &ctx->base;
    uint32_t count = ctx->config.factor_base_size;
    base->prime = calloc(count, sizeof(uint32_t));
    base->sqrt = calloc(count, sizeof(uint32_t));
    base->reciprocal = calloc(count, sizeof(uint32_t));
    base->logp = calloc(count, 1);
    if (!base->prime || !base->sqrt || !base->logp || !base->reciprocal) return 0;
    ctx->multiplier = ctx->config.multiplier;
    if (!ctx->multiplier) ctx->multiplier = choose_multiplier(ctx);
    mpz_mul_ui(ctx->kn, ctx->n, ctx->multiplier);
    ctx->q2 = mpz_fdiv_ui(ctx->kn, 8) == 1;

    for (uint32_t p = 2; base->count < count; p += p == 2 ? 1 : 2) {
        if (p > 2000000) return 0;
        if (!prime32(p)) continue;
        if (mpz_divisible_ui_p(ctx->n, p)) {
            mpz_set_ui(ctx->factor, p);
            return 1;
        }
        uint32_t root = nqs_sqrt32((uint32_t)mpz_fdiv_ui(ctx->kn, p), p);
        if (root == NQS_NONE) continue;
        uint32_t i = base->count++;
        base->prime[i] = p;
        base->sqrt[i] = root;
        base->reciprocal[i] = (uint32_t)(((UINT64_C(1) << 32) + p - 1) / p);
        base->logp[i] = (uint8_t)lround(log2(p));
        if (p < ctx->config.small_prime_cutoff) base->small = i + 1;
        if (p < NQS_BLOCK) base->medium = i + 1;
        if (p < 8192) base->trial = i + 1;
    }
    uint32_t inverse_count = NQS_REPORT_INVERSE ? base->medium : 0;
    if (inverse_count) {
        /* Report predicates share one immutable odd-inverse table.
         * Entry zero stays disabled: candidate construction removes every
         * factor of two before either report recovery path runs. */
        base->small_inverse = calloc(inverse_count, sizeof(uint32_t));
        if (!base->small_inverse) return 0;
        for (uint32_t i = 1; i < inverse_count; ++i)
            base->small_inverse[i] = nqs_odd_inverse32(base->prime[i]);
    }
    if (NQS_WORD_ROOTS) {
        /* Immutable division contexts are shared by all worker families. */
        base->word_moduli = calloc(count, sizeof(nqs_word_modulus));
        if (!base->word_moduli) return 0;
        for (uint32_t i = 0; i < count; ++i) {
            uint32_t p = base->prime[i];
            uint64_t mu = (uint64_t)(((__uint128_t)1 << 64) / p);
            base->word_moduli[i].reciprocal = mu;
            /* Unsigned wrap also gives zero when p divides 2^64 exactly. */
            base->word_moduli[i].radix64 = (uint32_t)(UINT64_C(0) - mu * p);
            if (NQS_WIDE_WORD_ROOTS) {
                uint64_t radix = base->word_moduli[i].radix64;
                base->word_moduli[i].radix128 = (uint32_t)(radix * radix % p);
            }
        }
    }
#if NQS_NEON
    if (NQS_SMALL_SPLIT_SINK)
        register_split_groups(base, (base->small + 7) & ~7U, base->trial);
    if (NQS_MEDIUM_SPLIT_SINK)
        register_split_groups(base, base->trial, base->medium);
#endif
    mpz_mul_ui(ctx->target_a, ctx->kn, 2);
    mpz_sqrt(ctx->target_a, ctx->target_a);
    mpz_fdiv_q_ui(ctx->target_a, ctx->target_a,
                  NQS_BLOCK * ctx->config.blocks * (ctx->q2 ? 2 : 1));
    base->block_shift = malloc((size_t)2 * ctx->config.blocks * count * sizeof(uint32_t));
    if (!base->block_shift) return 0;
    for (uint32_t block = 0; block < 2 * ctx->config.blocks; ++block) {
        int64_t offset = ((int64_t)ctx->config.blocks - block) * NQS_BLOCK;
        for (uint32_t i = 0; i < count; ++i) {
            int64_t residue = offset % (int64_t)base->prime[i];
            if (residue < 0) residue += base->prime[i];
            base->block_shift[(size_t)block * count + i] = (uint32_t)residue;
        }
    }
#if NQS_NEON
    if ((ctx->config.blocks == 1 || (NQS_WIDE_DIRECT && ctx->config.blocks <= 4))
        && count > base->medium) {
        base->large_groups = (count - base->medium + 15) / 16;
        base->single_hit_group = base->large_groups;
        base->two_hit_group = base->large_groups;
        base->large_weights = calloc(base->large_groups, 1);
        if (!base->large_weights) return 0;
        /* Exact shared weights are registered once. The rare crossover
         * groups and the incomplete tail keep individual scalar weights. */
        for (uint32_t g = 0; g < base->large_groups; ++g) {
            uint32_t i = base->medium + 16 * g;
            if (NQS_BOUNDED_WIDE_HITS
                && base->prime[i] >= ctx->config.blocks * NQS_BLOCK
                && base->two_hit_group == base->large_groups)
                base->two_hit_group = g;
            if (base->prime[i] >= 2 * ctx->config.blocks * NQS_BLOCK
                && base->single_hit_group == base->large_groups)
                base->single_hit_group = g;
            if (i + 16 > count) continue;
            uint8_t weight = base->logp[i];
            for (uint32_t j = 1; j < 16; ++j)
                if (base->logp[i + j] != weight) { weight = 0; break; }
            base->large_weights[g] = weight;
        }
    }
#endif
    uint64_t largest = base->prime[count - 1];
    if (NQS_SCORE_EXIT && base->small < count) {
        base->score_min_log = 31U - (uint32_t)__builtin_clz(base->prime[base->small]);
        /* A score weight no greater than bit_length(p) is bounded by
         * log2(p)+1. Validate this immutable property once, never per block.
         * Uniform vector groups were registered only for exact equal logs. */
        for (uint32_t i = base->small; i < count; ++i)
            if (!base->logp[i] || base->logp[i] > 32U - (uint32_t)__builtin_clz(base->prime[i]))
                base->score_min_log = 0;
        for (uint32_t g = 0; g < base->large_groups; ++g) {
            uint32_t start = base->medium + 16 * g;
            uint32_t end = start + 16 < count ? start + 16 : count;
            if (base->large_weights[g])
                for (uint32_t i = start; i < end; ++i)
                    if (base->large_weights[g] != base->logp[i]) base->score_min_log = 0;
        }
    }
    /* Setup admits only p<=2,000,000, so P^2<=4e12 fits u64 exactly. */
    ctx->base_square = largest * largest;
    ctx->large_bound = largest * ctx->config.large_prime_multiplier;
    if (ctx->config.dlp_exponent100) {
        mpz_t bound;
        mpz_init(bound);
        /* Reference DLP eligibility uses digits of kN, not N. A zero digit
         * cutoff explicitly permits a smaller forced experiment. MFBD is
         * rational, avoiding a whole-centibit truncation between table rows. */
        if (ctx->config.dlp_min_digits)
            mpz_ui_pow_ui(bound, 10, ctx->config.dlp_min_digits - 1);
        if (!ctx->config.dlp_min_digits || mpz_cmp(ctx->kn, bound) >= 0) {
            mpz_ui_pow_ui(bound, ctx->large_bound, ctx->config.dlp_exponent100);
            mpz_root(bound, bound, 100 * ctx->config.dlp_denominator);
            if (!mpz_fits_ulong_p(bound)) { mpz_clear(bound); return 0; }
            ctx->dlp_bound = mpz_get_ui(bound);
        }
        mpz_clear(bound);
    }
    return 1;
}

nqs_context *nqs_create(const char *decimal, const nqs_config *config) {
    if (!decimal || !config || strlen(decimal) > 91
        || config->factor_base_size < 128 || config->factor_base_size > 60000
        || !config->blocks || config->blocks > 8
        || !config->threads || config->threads > 64
        || !config->large_prime_multiplier || config->large_prime_multiplier > 1000
        || !config->threshold || config->threshold > 127
        || config->small_prime_cutoff < 2 || config->small_prime_cutoff > 1024
        || config->multiplier > 255 || !config->max_polynomials
        || config->max_relations > (1U << 24)
        || !config->row_excess || config->row_excess > 4096
        || config->max_relations < config->factor_base_size + 1 + config->row_excess
        || !config->dlp_denominator || config->dlp_denominator > 17
        || config->dlp_min_digits > 90
        || (config->dlp_exponent100
            && config->dlp_exponent100 < 100 * config->dlp_denominator)
        || config->dlp_exponent100 > 200 * config->dlp_denominator) return NULL;
    for (const char *p = decimal; *p; ++p) if (*p < '0' || *p > '9') return NULL;
    nqs_context *ctx = calloc(1, sizeof(*ctx));
    if (!ctx) return NULL;
    mpz_inits(ctx->n, ctx->kn, ctx->target_a, ctx->factor, NULL);
    if (pthread_mutex_init(&ctx->mutex, NULL)) {
        mpz_clears(ctx->n, ctx->kn, ctx->target_a, ctx->factor, NULL);
        free(ctx);
        return NULL;
    }
    if (pthread_cond_init(&ctx->condition, NULL)) {
        pthread_mutex_destroy(&ctx->mutex);
        mpz_clears(ctx->n, ctx->kn, ctx->target_a, ctx->factor, NULL);
        free(ctx);
        return NULL;
    }
    ctx->config = *config;
    if (mpz_set_str(ctx->n, decimal, 10) || mpz_cmp_ui(ctx->n, 2) < 0
        || mpz_sizeinbase(ctx->n, 2) < 120 || mpz_sizeinbase(ctx->n, 2) > 299
        || !nqs_setup(ctx)) {
        nqs_destroy(ctx);
        return NULL;
    }
    return ctx;
}

void nqs_destroy(nqs_context *ctx) {
    if (!ctx) return;
    nqs_cancel(ctx);
    if (ctx->started && !ctx->joined) {
        pthread_join(ctx->coordinator, NULL);
        ctx->joined = 1;
    }
    nqs_graph_clear(ctx);
    free(ctx->base.prime); free(ctx->base.sqrt); free(ctx->base.logp);
    free(ctx->base.reciprocal);
    free(ctx->base.small_inverse);
    free(ctx->base.word_moduli);
    free(ctx->base.block_shift);
    free(ctx->base.large_weights);
    mpz_clears(ctx->n, ctx->kn, ctx->target_a, ctx->factor, NULL);
    pthread_cond_destroy(&ctx->condition);
    pthread_mutex_destroy(&ctx->mutex);
    free(ctx);
}

const char *nqs_error(const nqs_context *ctx) {
    return ctx ? ctx->error : "invalid native SIQS context";
}

uint32_t nqs_prime(const nqs_context *ctx, uint32_t i) {
    return ctx && i < ctx->base.count ? ctx->base.prime[i] : 0;
}
