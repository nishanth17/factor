/* Word-sized realization of Factor's existing ECM setup and X:Z formulas.
 * Included by cofactor.c to share its original exact modular arithmetic. */
#ifndef NQS_GENERATED_FULL_WORD
#define NQS_GENERATED_FULL_WORD 0
#endif
_Static_assert(NQS_GENERATED_FULL_WORD == 0 || NQS_GENERATED_FULL_WORD == 1,
               "full-word generated ECM is a boolean");
#if NQS_GENERATED_WORD_ECM
#include "generated_ecm_plans.h"
#if NQS_GENERATED_FIXED_SETUP
#include "generated_ecm_setup.h"
#endif

typedef struct {
    uint64_t n, polls, stop_after;
    reducer mod;
    nqs_ecm_workspace *scratch;
    const _Atomic unsigned *stop;
    uint64_t *counts;
    unsigned stopped, curves;
} nqs_generated_work;

static void generated_count(nqs_generated_work *w, unsigned field) {
    if (w->counts) ++w->counts[field];
}

static int generated_poll(nqs_generated_work *w) {
    if (w->stopped) return 1;
    ++w->polls;
    if (atomic_load_explicit(w->stop, memory_order_relaxed)
        || (w->stop_after && w->polls >= w->stop_after)) w->stopped = 1;
    return w->stopped;
}

static int generated_eligible(uint64_t n) {
#if NQS_GENERATED_FULL_WORD
    return (n & 1) && n > UINT32_MAX;
#else
    return (n & 1) && n > UINT32_MAX && n < (UINT64_C(1) << 52);
#endif
}

#if NQS_GENERATED_FULL_WORD
static reducer generated_reduction(uint64_t n) {
    /* Eligibility proves odd n>2^32. Keep the established MR/rho
     * constructor separate; only this executor admits the full word. */
    reducer mod = {.n = n, .montgomery = 1};
    uint64_t inverse = 1;
    for (uint32_t j = 0; j < 6; ++j) inverse *= 2 - n * inverse;
    mod.negative_inverse = 0 - inverse;
    mod.one = UINT64_MAX % n + 1;
    if (mod.one == n) mod.one = 0;
    mod.r2 = (uint64_t)((__uint128_t)mod.one * mod.one % n);
    return mod;
}
#else
#define generated_reduction(n) reduction((n), 1)
#endif

static unsigned generated_plan(uint64_t n) {
    unsigned bits = 64 - (unsigned)__builtin_clzll(n);
    unsigned band = bits <= 40 ? 0 : bits <= 44 ? 1 : bits <= 48 ? 2 : 3;
    return band + (NQS_GENERATED_COMPACT_PLAN ? 4 : 0);
}

static uint64_t generated_sub(uint64_t a, uint64_t b, uint64_t n) {
    return a >= b ? a - b : n - (b - a);
}

#if NQS_GENERATED_FULL_WORD
static uint64_t generated_product(uint64_t a, uint64_t b, const reducer *m) {
    /* R=2^64, normalized a,b<n<R and odd n. Choose q=T_low*n^-1 modR,
     * so the low words of T=a*b and q*n cancel exactly. Then
     * z=(T-q*n)/R=T_high-(q*n)_high satisfies -n<z<n^2/R<n.
     * A high-word borrow identifies z<0. Unsigned wrapping addition of
     * n then gives exact z+n in[0,n), without a129-bit numerator. Keep
     * the reducer's negative-inverse field unchanged for shared users. */
    __uint128_t product = (__uint128_t)a * b;
    uint64_t q = 0 - (uint64_t)product * m->negative_inverse;
    uint64_t high = (uint64_t)(product >> 64);
    uint64_t other = (uint64_t)((__uint128_t)q * m->n >> 64);
    uint64_t value = high - other;
    return high < other ? value + m->n : value;
}

#else
static uint64_t generated_product(uint64_t a, uint64_t b, const reducer *m) {
    /* Only odd UINT32_MAX<n<2^52 enters this executor, in Montgomery form.
     * Let T=a*b and q=T_low*(-n^-1) mod2^64. The low word of q*n is
     * -T_low, so adding T+q*n carries exactly when T_low!=0. No low-word
     * q*n product or generic division arm is needed. The resulting high
     * word is<T/R+n<n^2/R+n<2n<2^53; one subtraction normalizes it. */
    __uint128_t product = (__uint128_t)a * b;
    uint64_t low = (uint64_t)product;
    uint64_t q = low * m->negative_inverse;
    uint64_t value = (uint64_t)(product >> 64)
                     + (uint64_t)((__uint128_t)q * m->n >> 64) + (low != 0);
    return value >= m->n ? value - m->n : value;
}

#endif

static uint64_t generated_encoded(uint64_t value, const reducer *m) {
    return generated_product(value, m->r2, m);
}

static uint64_t generated_gcd(nqs_generated_work *w, uint64_t value) {
    generated_count(w, 4);
    return gcd64(value, w->n);
}

static uint64_t generated_checked(nqs_generated_work *w, uint64_t divisor) {
    return divisor > 1 && divisor < w->n && w->n % divisor == 0 ? divisor : 0;
}

static uint64_t generated_inverse(uint64_t value, uint64_t n, uint64_t *divisor) {
    /* Successive remainder/coefficient rows satisfy
     * r_old*|t|+r*|t_old|=n, with opposite coefficient signs. Thus
     * |t_next|=|t_old|+q*|t|<=n/gcd<=n, including the final zero row.
     * Both q*|t| and the signed update fit128 even for full-u64 n. */
    uint64_t previous = n, remainder = value;
    __int128 coefficient = 0, next_coefficient = 1;
    while (remainder) {
        uint64_t quotient = previous / remainder;
        uint64_t next_remainder = previous % remainder;
        __int128 saved = coefficient - (__int128)quotient * next_coefficient;
        previous = remainder; remainder = next_remainder;
        coefficient = next_coefficient; next_coefficient = saved;
    }
    *divisor = previous;
    if (coefficient < 0) coefficient += n;
    return (uint64_t)coefficient;
}

static inline __attribute__((always_inline)) nqs_ecm_point generated_double(
    nqs_ecm_point p, uint64_t a24, const reducer *m) {
    uint64_t total = add_mod(p.x, p.z, m->n);
    uint64_t difference = generated_sub(p.x, p.z, m->n);
    uint64_t aa = generated_product(total, total, m);
    uint64_t bb = generated_product(difference, difference, m);
    uint64_t delta = generated_sub(aa, bb, m->n);
    return (nqs_ecm_point){generated_product(aa, bb, m),
        generated_product(delta, add_mod(bb, generated_product(a24, delta, m), m->n), m)};
}

static inline __attribute__((always_inline)) nqs_ecm_point generated_add(
    nqs_ecm_point p, nqs_ecm_point q, nqs_ecm_point difference, const reducer *m) {
    uint64_t u = generated_product(generated_sub(p.x, p.z, m->n),
                                  add_mod(q.x, q.z, m->n), m);
    uint64_t v = generated_product(add_mod(p.x, p.z, m->n),
                                  generated_sub(q.x, q.z, m->n), m);
    uint64_t total = add_mod(u, v, m->n), delta = generated_sub(u, v, m->n);
    return (nqs_ecm_point){generated_product(difference.z, generated_product(total, total, m), m),
        generated_product(difference.x, generated_product(delta, delta, m), m)};
}

static nqs_ecm_point generated_ladder(nqs_ecm_point p, uint32_t scalar,
                                      uint64_t a24, const reducer *m) {
    /* core.scalar_multiply's adjacent-multiple invariant, with the same
     * infinity convention. No scalar exceeds the registered small envelope. */
    if (!p.x && !p.z) return p;
    if (!scalar || !p.z) return (nqs_ecm_point){m->one, 0};
    if (!p.x) return scalar & 1 ? p : (nqs_ecm_point){m->one, 0};
    if (scalar == 1) return p;
    nqs_ecm_point left = p, right = generated_double(p, a24, m);
    unsigned top = 31 - (unsigned)__builtin_clz(scalar);
    for (uint32_t bit = UINT32_C(1) << (top - 1); bit; bit >>= 1) {
        nqs_ecm_point joined = generated_add(left, right, p, m);
        if (scalar & bit) { right = generated_double(right, a24, m); left = joined; }
        else { left = generated_double(left, a24, m); right = joined; }
    }
    return left;
}

#include "generated_ecm_chains.h"

static int generated_setup(nqs_generated_work *w, unsigned curve,
                            nqs_ecm_point *point, uint64_t *a24, uint64_t *factor) {
    /* Reproducible sigma=6+index, directly from core.setup_curve. With at
     * most32 curves, u<=1364,v<=148; cubes,16*u³*v and the signed numerator
     * have magnitude <2^43. Reduce before encoding, whose inputs must be<n. */
#if NQS_GENERATED_FIXED_SETUP
    const nqs_ecm_setup *setup = generated_setups + curve;
    uint64_t x = setup->x, z = setup->z;
    uint64_t denominator = setup->denominator, negative = setup->negative;
    /* Every point coordinate fits u32. For sigma6..13 both remaining
     * constants also fit u32<n; later curves retain exact reduction. */
    if (curve >= 8) { denominator %= w->n; negative %= w->n; }
    uint64_t divisor;
#else
    uint64_t sigma = 6 + curve, u = sigma * sigma - 5, v = 4 * sigma;
    uint64_t x = u * u * u, z = v * v * v;
    uint64_t denominator = (16 * x * v) % w->n, divisor;
#endif
    uint64_t inverse = generated_inverse(denominator, w->n, &divisor);
    generated_count(w, 4);
    *factor = generated_checked(w, divisor);
    if (divisor != 1) return 0;
#if NQS_GENERATED_FIXED_SETUP
    uint64_t residue = negative ? w->n - negative : 0;
#else
    int64_t difference = (int64_t)v - (int64_t)u;
    int64_t numerator = difference * difference * difference * (int64_t)(3 * u + v);
#if NQS_GENERATED_FULL_WORD
    /* The constant numerator has magnitude<2^43; its negation fits i64.
     * Reducing its magnitude avoids casting a full-u64 modulus to i64. */
    uint64_t magnitude = numerator < 0 ? (uint64_t)(-numerator) : (uint64_t)numerator;
    uint64_t residue = magnitude % w->n;
    if (numerator < 0 && residue) residue = w->n - residue;
#else
    int64_t residue = numerator % (int64_t)w->n;
    if (residue < 0) residue += (int64_t)w->n;
#endif
#endif
    *a24 = generated_product(generated_encoded((uint64_t)residue, &w->mod),
                             generated_encoded(inverse, &w->mod), &w->mod);
#if NQS_GENERATED_FIXED_SETUP
    *point = (nqs_ecm_point){generated_encoded(x, &w->mod),
                             generated_encoded(z, &w->mod)};
    /* D is a unit here. For N=(v-u)^3(3u+v), a24=N/D and A=4a24-2,
     * D²(A²-4)=16*N*(N-D). The generated eight linear sigma factors
     * have exactly the odd prime support of this integer. Their constant
     * divisibility checks prove nonsingularity without a second Euclid GCD.
     * Any failed certificate retains the original exact factor/retry path. */
    if (generated_setup_unit(w->n, curve)) return 1;
#else
    *point = (nqs_ecm_point){generated_encoded(x % w->n, &w->mod), generated_encoded(z % w->n, &w->mod)};
#endif
    uint64_t two = add_mod(w->mod.one, w->mod.one, w->n);
    uint64_t four = add_mod(two, two, w->n);
    uint64_t twice_a24 = add_mod(*a24, *a24, w->n);
    uint64_t a = generated_sub(add_mod(twice_a24, twice_a24, w->n), two, w->n);
    divisor = generated_gcd(w, generated_sub(generated_product(a, a, &w->mod), four, w->n));
    *factor = generated_checked(w, divisor);
    return divisor == 1;
}

static nqs_ecm_point generated_stage1(nqs_generated_work *w, nqs_ecm_point p,
                                      uint64_t a24, const nqs_ecm_plan *plan) {
    for (unsigned j = 0; j < plan->unit_count; ++j) {
        if (generated_poll(w)) return p;
        p = generated_multiply(p, plan->units[j].power, a24, &w->mod);
        generated_count(w, 2);
    }
    return p;
}

static uint64_t generated_unit_replay(nqs_generated_work *w, nqs_ecm_point p,
                                       uint64_t a24, const nqs_ecm_plan *plan) {
    generated_count(w, 8);
    for (unsigned j = 0; j < plan->unit_count; ++j) {
        for (unsigned k = 0; k < plan->units[j].exponent; ++k) {
            if (generated_poll(w)) return 0;
            p = generated_multiply(p, plan->units[j].prime, a24, &w->mod);
            uint64_t divisor = generated_gcd(w, p.z);
            if (generated_checked(w, divisor)) return divisor;
            if (divisor == w->n) return generated_checked(w, generated_gcd(w, p.x));
        }
    }
    return 0;
}

static uint64_t generated_batch(nqs_generated_work *w, uint64_t product,
                                 unsigned count) {
    if (generated_poll(w)) return 0;
    uint64_t divisor = generated_gcd(w, product);
    if (generated_checked(w, divisor)) return divisor;
    if (divisor == w->n) {
        generated_count(w, 8);
        /* Retain every term until the product is checked. A mixed-factor
         * zero product is recovered in order; zero terms need not end the
         * remaining bounded continuation if no proper factor is available. */
        for (unsigned j = 0; j < count; ++j) {
            if (generated_poll(w)) return 0;
            divisor = generated_gcd(w, w->scratch->terms[j]);
            if (generated_checked(w, divisor)) return divisor;
        }
    }
    return 0;
}

static int generated_babies(nqs_generated_work *w, nqs_ecm_point p, uint64_t a24,
                             nqs_ecm_point *stride) {
#if NQS_GENERATED_SHARED_BABIES
    int result = generated_shared_babies(w, p, a24, stride);
    if (result) return result == 1;
    /* Retry the original point with independent scalar actions when the
     * shared graph encounters an exceptional known difference. */
#endif
    static const uint8_t distance[] = {1, 7, 11, 13, 17, 19, 23, 29};
    for (unsigned j = 0; j < 8; ++j) {
        if (generated_poll(w)) return 0;
        w->scratch->baby[j] = generated_multiply(p, distance[j], a24, &w->mod);
    }
    if (generated_poll(w)) return 0;
    *stride = generated_multiply(p, 60, a24, &w->mod);
    return 1;
}

static nqs_ecm_point generated_next_giant(unsigned current, nqs_ecm_point giant,
                                          nqs_ecm_point previous,
                                          nqs_ecm_point stride, uint64_t a24,
                                          const reducer *m) {
    /* [60]Q,[120]Q begin with a double. Later adjacent giants differ by
     * [60]Q, so the previous giant supplies the differential-add operand. */
    return current == 1 ? generated_double(giant, a24, m)
                        : generated_add(giant, stride, previous, m);
}

static inline uint64_t generated_cross(nqs_ecm_point giant, nqs_ecm_point baby,
                                        uint64_t giant_product,
                                        uint64_t baby_product, const reducer *m) {
#if NQS_GENERATED_CROSS_PRODUCTS
    /* (Xg-Xb)(Zg+Zb)+Xb*Zb-Xg*Zg = Xg*Zb-Xb*Zg, in the same
     * Montgomery representation. Each point product is cached once. */
    uint64_t term = generated_product(generated_sub(giant.x, baby.x, m->n),
                                       add_mod(giant.z, baby.z, m->n), m);
    return generated_sub(add_mod(term, baby_product, m->n), giant_product, m->n);
#else
    (void)giant_product; (void)baby_product;
    return generated_sub(generated_product(giant.x, baby.z, m),
                           generated_product(baby.x, giant.z, m), m->n);
#endif
}

static uint64_t generated_stage2(nqs_generated_work *w, nqs_ecm_point p,
                                  uint64_t a24, const nqs_ecm_plan *plan) {
    nqs_ecm_point stride;
    if (!generated_babies(w, p, a24, &stride)) return 0;
#if NQS_GENERATED_CROSS_PRODUCTS
    for (unsigned j = 0; j < 8; ++j)
        w->scratch->baby_products[j] = generated_product(
            w->scratch->baby[j].x, w->scratch->baby[j].z, &w->mod);
#endif
    nqs_ecm_point giant = stride, previous = {w->mod.one, 0};
    uint64_t product = w->mod.one;
    unsigned count = 0;
    for (unsigned center = 1; center < plan->center_count; ++center) {
        if (generated_poll(w)) return 0;
        uint8_t mask = plan->pairs[center];
        uint64_t giant_product = 0;
#if NQS_GENERATED_CROSS_PRODUCTS
        if (mask) giant_product = generated_product(giant.x, giant.z, &w->mod);
#endif
        while (mask) {
            unsigned index = (unsigned)__builtin_ctz((unsigned)mask);
            nqs_ecm_point baby = w->scratch->baby[index];
            uint64_t baby_product = 0;
#if NQS_GENERATED_CROSS_PRODUCTS
            baby_product = w->scratch->baby_products[index];
#endif
            uint64_t term = generated_cross(giant, baby, giant_product,
                                             baby_product, &w->mod);
            w->scratch->terms[count++] = term;
            product = generated_product(product, term, &w->mod);
            generated_count(w, 3);
            mask &= (uint8_t)(mask - 1);
            if (count == 32) {
                uint64_t factor = generated_batch(w, product, count);
                if (factor || w->stopped) return factor;
                product = w->mod.one; count = 0;
            }
        }
        nqs_ecm_point next = generated_next_giant(center, giant, previous, stride, a24, &w->mod);
        previous = giant; giant = next;
    }
    return count ? generated_batch(w, product, count) : 0;
}

static uint64_t generated_execute(nqs_generated_work *w) {
    if (!generated_eligible(w->n) || generated_poll(w)) return 0;
    w->mod = generated_reduction(w->n);
    const nqs_ecm_plan *plan = ecm_plans + generated_plan(w->n);
    for (unsigned curve = 0; curve < w->curves; ++curve) {
        if (generated_poll(w)) return 0;
        generated_count(w, 1);
        nqs_ecm_point p;
        uint64_t a24, factor;
        int usable = generated_setup(w, curve, &p, &a24, &factor);
        if (generated_poll(w)) return 0;
        if (factor) return factor;
        if (!usable) continue;
        nqs_ecm_point initial = p;
        p = generated_stage1(w, p, a24, plan);
        if (generated_poll(w)) return 0;
        uint64_t divisor = generated_gcd(w, p.z);
        if (generated_checked(w, divisor)) return divisor;
        if (divisor == w->n) {
            factor = generated_unit_replay(w, initial, a24, plan);
            if (w->stopped || factor) return factor;
            continue;
        }
        factor = generated_stage2(w, p, a24, plan);
        if (generated_poll(w)) return 0;
        if (factor) return generated_checked(w, factor);
    }
    return 0;
}
#endif

int nqs_debug_generated_babies(uint64_t n, uint64_t x, uint64_t z, uint64_t a24,
                                uint32_t stop_after, uint64_t *values, size_t length) {
    if (!values || length != 20 || x >= n || z >= n || a24 >= n || !(x | z)) return 0;
#if NQS_GENERATED_WORD_ECM
    if (!generated_eligible(n)) return 0;
    _Atomic unsigned stop = 0;
    nqs_ecm_workspace scratch;
    uint64_t counters[10] = {0};
    nqs_generated_work w = {.n = n, .stop = &stop, .scratch = &scratch,
        .mod = generated_reduction(n), .stop_after = stop_after, .counts = counters};
    nqs_ecm_point p = {generated_encoded(x, &w.mod), generated_encoded(z, &w.mod)};
    nqs_ecm_point stride;
    if (!generated_babies(&w, p, generated_encoded(a24, &w.mod), &stride)) return 0;
    for (unsigned j = 0; j < 8; ++j) {
        values[2*j] = generated_product(scratch.baby[j].x, 1, &w.mod);
        values[2*j+1] = generated_product(scratch.baby[j].z, 1, &w.mod);
    }
    values[16] = generated_product(stride.x, 1, &w.mod);
    values[17] = generated_product(stride.z, 1, &w.mod);
    values[18] = counters[9]; values[19] = w.polls;
    return 1;
#else
    (void)stop_after;
    return 0;
#endif
}

int nqs_debug_generated_cross(uint64_t n, uint64_t gx, uint64_t gz,
                               uint64_t bx, uint64_t bz, uint64_t *value) {
    if (!value || gx >= n || gz >= n || bx >= n || bz >= n) return 0;
#if NQS_GENERATED_WORD_ECM
    if (!generated_eligible(n)) return 0;
    reducer m = generated_reduction(n);
    nqs_ecm_point giant = {generated_encoded(gx, &m), generated_encoded(gz, &m)};
    nqs_ecm_point baby = {generated_encoded(bx, &m), generated_encoded(bz, &m)};
    uint64_t term = generated_cross(giant, baby,
        generated_product(giant.x, giant.z, &m),
        generated_product(baby.x, baby.z, &m), &m);
    *value = generated_product(term, 1, &m);
    return 1;
#else
    return 0;
#endif
}

int nqs_debug_generated_product(uint64_t a, uint64_t b, uint64_t n,
                                 uint64_t *value) {
    if (!value || a >= n || b >= n) return 0;
#if NQS_GENERATED_WORD_ECM
    if (!generated_eligible(n)) return 0;
    reducer m = generated_reduction(n);
    uint64_t product = generated_product(generated_encoded(a, &m),
                                          generated_encoded(b, &m), &m);
    *value = generated_product(product, 1, &m);
    return 1;
#else
    return 0;
#endif
}

int nqs_debug_generated_multiply(uint64_t n, uint64_t x, uint64_t z,
                                  uint64_t a24, uint32_t scalar,
                                  uint64_t *values, size_t length) {
    if (!values || length != 2 || scalar > 112 || x >= n || z >= n
        || a24 >= n || !(x | z)) return 0;
#if NQS_GENERATED_WORD_ECM
    if (!generated_eligible(n)) return 0;
    reducer m = generated_reduction(n);
    nqs_ecm_point p = {generated_encoded(x, &m), generated_encoded(z, &m)};
    nqs_ecm_point result = generated_multiply(p, scalar, generated_encoded(a24, &m), &m);
    values[0] = generated_product(result.x, 1, &m);
    values[1] = generated_product(result.z, 1, &m);
    return 1;
#else
    return 0;
#endif
}

int nqs_debug_generated_ecm(uint64_t n, uint32_t curves, uint32_t stop_after,
                            uint64_t *values, size_t length) {
    if (!values || length != 10 || !curves || curves > 32) return 0;
    for (size_t j = 0; j < length; ++j) values[j] = 0;
#if NQS_GENERATED_WORD_ECM
    _Atomic unsigned stop = 0;
    nqs_ecm_workspace scratch;
    nqs_generated_work work = {.n = n, .stop = &stop, .scratch = &scratch,
                               .counts = values, .stop_after = stop_after, .curves = curves};
    values[7] = generated_eligible(n);
    values[0] = generated_execute(&work);
    values[5] = work.polls; values[6] = work.stopped;
#else
    (void)n; (void)stop_after;
#endif
    return 1;
}

int nqs_debug_generated_setup(uint64_t n, uint32_t curve,
                               uint64_t *values, size_t length) {
    if (!values || length != 7 || curve >= 32) return 0;
#if NQS_GENERATED_WORD_ECM
    if (!generated_eligible(n)) return 0;
    for (size_t j = 0; j < length; ++j) values[j] = 0;
    uint64_t counts[10] = {0};
    _Atomic unsigned stop = 0;
    nqs_generated_work work = {.n = n, .stop = &stop, .counts = counts,
                               .mod = generated_reduction(n)};
    nqs_ecm_point point;
    uint64_t a24, factor;
    int accepted = generated_setup(&work, curve, &point, &a24, &factor);
    if (accepted) {
        values[0] = generated_product(point.x, 1, &work.mod);
        values[1] = generated_product(point.z, 1, &work.mod);
        values[2] = generated_product(a24, 1, &work.mod);
    }
    values[3] = factor; values[4] = (uint64_t)accepted;
    values[5] = accepted && NQS_GENERATED_FIXED_SETUP && counts[4] == 1;
    values[6] = counts[4];
    return 1;
#else
    (void)n;
    return 0;
#endif
}

int nqs_debug_generated_curve(uint64_t n, uint32_t curve, uint32_t center,
                              uint64_t *values, size_t length) {
    if (!values || length != 29 || curve >= 32) return 0;
    for (size_t j = 0; j < length; ++j) values[j] = 0;
#if NQS_GENERATED_WORD_ECM
    if (!generated_eligible(n)) return 0;
    const nqs_ecm_plan *plan = ecm_plans + generated_plan(n);
    if (center >= plan->center_count) return 0;
    _Atomic unsigned stop = 0;
    nqs_ecm_workspace scratch;
    nqs_generated_work work = {.n = n, .stop = &stop, .scratch = &scratch, .mod = generated_reduction(n)};
    nqs_ecm_point p;
    uint64_t a24, factor;
    values[3] = plan->b1; values[4] = plan->b2;
    values[9] = 6 + curve; values[10] = work.mod.one;
    if (!generated_setup(&work, curve, &p, &a24, &factor)) {
        values[8] = factor ? factor : n;
        return 1;
    }
    values[0] = generated_product(p.x, 1, &work.mod);
    values[1] = generated_product(p.z, 1, &work.mod);
    values[2] = generated_product(a24, 1, &work.mod);
    p = generated_stage1(&work, p, a24, plan);
    values[5] = generated_product(p.x, 1, &work.mod);
    values[6] = generated_product(p.z, 1, &work.mod);
    values[7] = gcd64(p.z, n);
    if (center) {
        nqs_ecm_point stride;
        if (!generated_babies(&work, p, a24, &stride)) return 0;
        nqs_ecm_point giant = stride, previous = {work.mod.one, 0};
        for (unsigned j = 1; j < center; ++j) {
            nqs_ecm_point next = generated_next_giant(j, giant, previous, stride, a24, &work.mod);
            previous = giant; giant = next;
        }
        values[11] = generated_product(giant.x, 1, &work.mod);
        values[12] = generated_product(giant.z, 1, &work.mod);
        for (unsigned j = 0; j < 8; ++j) {
            values[13 + 2 * j] = generated_product(scratch.baby[j].x, 1, &work.mod);
            values[14 + 2 * j] = generated_product(scratch.baby[j].z, 1, &work.mod);
        }
    }
    return 1;
#else
    (void)n; (void)center;
    return 0;
#endif
}

int nqs_debug_generated_batch(uint64_t n, const uint64_t *terms, size_t count,
                              uint32_t stop_after, uint64_t *values, size_t length) {
    if (!terms || !count || count > 32 || !values || length != 3) return 0;
    for (size_t j = 0; j < length; ++j) values[j] = 0;
#if NQS_GENERATED_WORD_ECM
    if (!generated_eligible(n)) return 0;
    _Atomic unsigned stop = 0;
    nqs_ecm_workspace scratch;
    uint64_t counters[10] = {0};
    nqs_generated_work work = {.n = n, .stop = &stop, .scratch = &scratch,
        .mod = generated_reduction(n), .stop_after = stop_after, .counts = counters};
    uint64_t product = work.mod.one;
    for (size_t j = 0; j < count; ++j) {
        if (terms[j] >= n) return 0;
        scratch.terms[j] = generated_encoded(terms[j], &work.mod);
        product = generated_product(product, scratch.terms[j], &work.mod);
    }
    values[0] = generated_batch(&work, product, (unsigned)count);
    values[1] = work.stopped; values[2] = counters[8];
    return 1;
#else
    (void)n; (void)stop_after;
    return 0;
#endif
}
