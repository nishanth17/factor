/* Fixed-curve word ECM. Adapted formulas/tables: Ben Buhrow (2014),
 * Jeff Hurchalla (2022); BSD terms in WORD_ECM_LICENSE.txt. */
#include "internal.h"

#if NQS_WORD_ECM
#include "word_ecm_tables.h"

typedef struct { uint64_t x, z; } word_point;
typedef struct {
    const _Atomic unsigned *stop;
    uint64_t curves, stage1, stage2, polls, stop_after;
    unsigned stopped;
} word_work;

static int stopped(word_work *work) {
    if (work->stopped) return 1;
    ++work->polls;
    if (atomic_load_explicit(work->stop, memory_order_relaxed)
        || (work->stop_after && work->polls >= work->stop_after)) {
        work->stopped = 1;
        return 1;
    }
    return 0;
}

static uint64_t add(uint64_t a, uint64_t b, uint64_t n) {
    return a >= n - b ? a - (n - b) : a + b;
}

static uint64_t sub(uint64_t a, uint64_t b, uint64_t n) {
    return a >= b ? a - b : n - (b - a);
}

static uint64_t product(uint64_t a, uint64_t b, uint64_t n, uint64_t inverse) {
    /* a<2^64, b<n<2^52 imply T<n*2^64. The low words of T and m*n
     * agree. Their high words are each <n, so subtraction is in (-n,n).
     * high(T)+n<2n<2^53 cannot overflow. Low-word multiplication wraps
     * intentionally in Z/(2^64); the result is canonical and <n. */
    __uint128_t t = (__uint128_t)a * b;
    uint64_t high = (uint64_t)(t >> 64);
    uint64_t m = (uint64_t)t * inverse;
    uint64_t correction = (uint64_t)((__uint128_t)m * n >> 64);
    return high >= correction ? high - correction : high + n - correction;
}

static uint64_t inverse_radix(uint64_t n) {
    uint64_t inverse = 1;
    for (unsigned j = 0; j < 6; ++j) inverse *= 2 - n * inverse;
    return inverse;
}

static uint64_t gcd(uint64_t a, uint64_t b) {
    while (b) { uint64_t r = a % b; a = b; b = r; }
    return a;
}

static uint64_t inverse_mod(uint64_t a, uint64_t n, uint64_t *divisor) {
    uint64_t old_r = n, r = a;
    __int128 old_t = 0, t = 1;
    while (r) {
        uint64_t quotient = old_r / r, next_r = old_r % r;
        /* Euclidean convergent coefficients have magnitude <=n/gcd.
         * quotient<n and |t|<=n give each product <n²<2^104; signed128
         * is ample even before cancellation. Remainders strictly decrease. */
        __int128 next_t = old_t - (__int128)quotient * t;
        old_r = r; r = next_r;
        old_t = t; t = next_t;
    }
    *divisor = old_r;
    return (uint64_t)(old_t < 0 ? old_t + n : old_t);
}

static word_point sum(word_point a, word_point b, word_point difference,
                      uint64_t n, uint64_t inverse) {
    uint64_t u = product(sub(a.x, a.z, n), add(b.x, b.z, n), n, inverse);
    uint64_t v = product(add(a.x, a.z, n), sub(b.x, b.z, n), n, inverse);
    uint64_t plus = add(u, v, n), minus = sub(u, v, n);
    return (word_point){product(product(plus, plus, n, inverse), difference.z, n, inverse),
                        product(product(minus, minus, n, inverse), difference.x, n, inverse)};
}

static word_point twice(word_point p, uint64_t s, uint64_t n, uint64_t inverse) {
    uint64_t plus = add(p.x, p.z, n), minus = sub(p.x, p.z, n);
    uint64_t u = product(minus, minus, n, inverse);
    uint64_t v = product(plus, plus, n, inverse), delta = sub(v, u, n);
    uint64_t z = product(add(u, product(delta, s, n, inverse), n), delta, n, inverse);
    return (word_point){product(u, v, n, inverse), z};
}

static word_point multiply(word_point p, uint32_t scalar, uint64_t s,
                           uint64_t n, uint64_t inverse) {
    /* Exact binary ladder for the small registered odd scalars (3..61).
     * The adjacent multiples always differ by the original point. */
    word_point a = p, b = twice(p, s, n, inverse);
    uint32_t bit = UINT32_C(1) << (31 - __builtin_clz(scalar));
    while ((bit >>= 1)) {
        word_point joined = sum(a, b, p, n, inverse);
        if (scalar & bit) { b = twice(b, s, n, inverse); a = joined; }
        else { a = twice(a, s, n, inverse); b = joined; }
    }
    return a;
}

static word_point chain(word_point p, const uint8_t *program, size_t length,
                        uint64_t s, uint64_t n, uint64_t inverse) {
    word_point a = p, b = p, difference = p;
    for (size_t j = 0; j < length; ++j) {
        switch (program[j]) {
        case 0:
            b = difference = p;
            a = twice(p, s, n, inverse);
            break;
        case 3: {
            word_point joined = sum(b, a, difference, n, inverse);
            difference = b; b = a; a = joined;
            break;
        }
        case 4: {
            word_point joined = sum(b, a, difference, n, inverse);
            difference = b; b = joined;
            break;
        }
        case 5:
            b = sum(b, a, difference, n, inverse);
            a = twice(a, s, n, inverse);
            break;
        case 6:
            p = sum(a, b, difference, n, inverse);
            break;
        }
    }
    return p;
}

static uint32_t bound(uint64_t n) {
    unsigned bits = 64 - (unsigned)__builtin_clzll(n);
    return bits <= 40 ? 27 : bits <= 44 ? 47 : bits <= 48 ? 70 : 85;
}

static word_point stage1(word_point p, uint32_t b1, uint64_t s,
                         uint64_t n, uint64_t inverse) {
    for (uint32_t q = 2; q < b1 * 4; q *= 2) p = twice(p, s, n, inverse);
    if (b1 < 70) {
        static const uint8_t scalars[] = {3,3,3,5,5,7,11,13,17,19,23};
        for (size_t j = 0; j < sizeof(scalars); ++j)
            p = multiply(p, scalars[j], s, n, inverse);
        if (b1 == 47) {
            static const uint8_t extra[] = {3,29,31,37,41,43};
            for (size_t j = 0; j < sizeof(extra); ++j)
                p = multiply(p, extra[j], s, n, inverse);
        }
    } else if (b1 == 70) {
        p = chain(p, chain70, sizeof(chain70), s, n, inverse);
    } else {
        p = chain(p, chain85, sizeof(chain85), s, n, inverse);
        p = multiply(p, 61, s, n, inverse);
    }
    return p;
}

static uint64_t cross(word_point giant, word_point baby, uint64_t giant_product,
                       uint64_t baby_product, uint64_t n, uint64_t inverse) {
    /* (Xr-Xd)(Zr+Zd)+XdZd-XrZr = XrZd-XdZr, in Montgomery form. */
    uint64_t v = product(sub(giant.x, baby.x, n), add(giant.z, baby.z, n), n, inverse);
    return sub(add(v, baby_product, n), giant_product, n);
}

static uint64_t stage2(word_point p, uint32_t b1, uint64_t s, uint64_t n,
                       uint64_t inverse, uint64_t one, word_work *work) {
    word_point baby[18] = {{0, 0}};
    uint64_t baby_product[18] = {0};
    baby[1] = p;
    baby[2] = twice(p, s, n, inverse);
    word_point three = sum(baby[1], baby[2], baby[1], n, inverse);
    word_point six = twice(three, s, n, inverse);
    word_point five = sum(three, baby[2], baby[1], n, inverse);
    baby[3] = five;
    baby[4] = sum(six, five, baby[1], n, inverse);
    unsigned previous = 3, current = 4;
    for (unsigned j = 5; j + 12 < 60; j += 6) {
        unsigned next = point_index[j + 12];
        baby[next] = sum(six, baby[current], baby[previous], n, inverse);
        previous = current; current = next;
    }
    baby[3] = sum(six, baby[1], five, n, inverse);
    previous = 1; current = 3;
    for (unsigned j = 1; j + 12 < 60; j += 6) {
        unsigned next = point_index[j + 12];
        baby[next] = sum(six, baby[current], baby[previous], n, inverse);
        previous = current; current = next;
    }
    for (unsigned j = 1; j < 18; ++j)
        baby_product[j] = product(baby[j].x, baby[j].z, n, inverse);

    word_point sixty = sum(baby[9], baby[10], baby[2], n, inverse);
    word_point four = twice(baby[2], s, n, inverse);
    word_point difference = sum(baby[point_index[17]], baby[point_index[13]], four, n, inverse);
    word_point ninety = sum(sixty, difference, difference, n, inverse);
    word_point stride = sum(ninety, difference, sixty, n, inverse);
    word_point giant = sum(stride, difference, ninety, n, inverse);
    uint64_t accumulator = one;

    if (b1 <= 70) {
        static const uint8_t pre27[] = {59,53,49,47,43,37,31,29,23,19,17,11,7,1,13,41};
        static const uint8_t pre47[] = {43,37,31,29,23,19,17,11,7,1,13,41,47,49,59};
        static const uint8_t pre70[] = {49,47,41,37,31,23,19,17,13,11,7,29,43,53,59};
        const uint8_t *steps = b1 == 27 ? pre27 : b1 == 47 ? pre47 : pre70;
        size_t length = b1 == 27 ? sizeof(pre27) : sizeof(pre47);
        word_point start = b1 == 70 ? stride : ninety;
        uint64_t start_product = product(start.x, start.z, n, inverse);
        for (size_t j = 0; j < length; ++j) {
            unsigned k = point_index[steps[j]];
            uint64_t next = product(accumulator, cross(start, baby[k], start_product,
                                      baby_product[k], n, inverse), n, inverse);
            if (!next) break;  /* Preserve the last useful proper-gcd product. */
            accumulator = next;
        }
    }
    if (stopped(work)) return 0;
    const uint8_t *steps = b1 == 27 ? pairs27 : b1 == 47 ? pairs47
                                 : b1 == 70 ? pairs70 : pairs85;
    size_t length = b1 == 27 ? sizeof(pairs27) : b1 == 47 ? sizeof(pairs47)
                           : b1 == 70 ? sizeof(pairs70) : sizeof(pairs85);
    uint64_t giant_product = product(giant.x, giant.z, n, inverse);
    unsigned since_poll = 0;
    for (size_t j = 0; j < length; ++j) {
        if (++since_poll == 32) {
            since_poll = 0;
            if (stopped(work)) return 0;
        }
        if (!steps[j]) {
            word_point old = giant;
            giant = sum(giant, stride, difference, n, inverse);
            difference = old;
            giant_product = product(giant.x, giant.z, n, inverse);
            ++j;
        }
        unsigned k = point_index[steps[j]];
        uint64_t next = product(accumulator, cross(giant, baby[k], giant_product,
                                    baby_product[k], n, inverse), n, inverse);
        if (!next) break;
        accumulator = next;
    }
    ++work->stage2;
    return accumulator;
}

static int curve(unsigned index, uint64_t n, uint64_t inverse, uint64_t one,
                  uint64_t r2, word_point *p, uint64_t *s, uint64_t *divisor) {
    static const uint64_t x[] = {1560896,51312965696,30693697091,281784327616,
                                 326229015104,85184,716917375,17495004736};
    static const uint64_t z[] = {85184,14526784,11239424,34012224,36594368,21952,1728000,8489664};
    static const uint64_t negative[] = {146313216,476803160866816,236251574395731,
        4838810084806656,5902145938870272,655360,1305683671875,109380272541696};
    static const uint64_t denominator[] = {1098870784,200325818077184,110006210374144,
        1460769954361344,1732928528232448,38162432,1376481360000,57103695458304};
    uint64_t d = product(denominator[index], one, n, inverse);
    uint64_t inv_d = inverse_mod(d, n, divisor);
    if (*divisor != 1) return 0;
    uint64_t numerator = product(negative[index], r2, n, inverse);
    numerator = numerator ? n - numerator : 0;
    *s = product(numerator, product(inv_d, r2, n, inverse), n, inverse);
    *p = (word_point){product(x[index], r2, n, inverse), product(z[index], r2, n, inverse)};
    return 1;
}

static int eligible(uint64_t n) {
    return (n & 1) && n > UINT32_MAX && n < (UINT64_C(1) << 52);
}

static uint64_t execute(uint64_t n, word_work *work) {
    if (!eligible(n) || stopped(work)) return 0;
    uint64_t inverse = inverse_radix(n), one = (0 - n) % n;
    uint64_t r2 = (uint64_t)((__uint128_t)one * one % n);
    uint32_t b1 = bound(n);
    for (unsigned j = 0; j < 8; ++j) {
        if (stopped(work)) return 0;
        ++work->curves;
        word_point p;
        uint64_t s, divisor;
        if (!curve(j, n, inverse, one, r2, &p, &s, &divisor)) {
            if (stopped(work)) return 0;
            if (divisor > 1 && divisor < n && n % divisor == 0) return divisor;
            continue;
        }
        if (stopped(work)) return 0;
        p = stage1(p, b1, s, n, inverse);
        ++work->stage1;
        if (stopped(work)) return 0;
        divisor = gcd(p.z, n);
        if (divisor > 1 && divisor < n && n % divisor == 0) return divisor;
        uint64_t accumulator = stage2(p, b1, s, n, inverse, one, work);
        if (stopped(work)) return 0;
        divisor = gcd(accumulator, n);
        if (divisor > 1 && divisor < n && n % divisor == 0) return divisor;
    }
    return 0;
}
#endif

uint64_t nqs_word_ecm(uint64_t n, const _Atomic unsigned *stop) {
#if NQS_WORD_ECM
    word_work work = {.stop = stop};
    return execute(n, &work);
#else
    (void)n; (void)stop;
    return 0;
#endif
}

int nqs_debug_word_ecm(uint64_t n, uint32_t stop_after, uint64_t *values, size_t length) {
    if (!values || length != 7) return 0;
    for (size_t j = 0; j < length; ++j) values[j] = 0;
#if NQS_WORD_ECM
    _Atomic unsigned stop = 0;
    word_work work = {.stop = &stop, .stop_after = stop_after};
    values[0] = execute(n, &work);
    values[1] = work.curves; values[2] = work.stage1; values[3] = work.stage2;
    values[4] = work.polls; values[5] = work.stopped; values[6] = eligible(n);
#else
    (void)n; (void)stop_after;
#endif
    return 1;
}

int nqs_debug_word_ecm_curve(uint64_t n, uint32_t index, uint64_t *values, size_t length) {
    if (!values || length != 9 || index >= 8) return 0;
#if NQS_WORD_ECM
    if (!eligible(n)) return 0;
    uint64_t inverse = inverse_radix(n), one = (0 - n) % n;
    uint64_t r2 = (uint64_t)((__uint128_t)one * one % n), s, divisor;
    word_point p;
    values[8] = 0;
    if (!curve(index, n, inverse, one, r2, &p, &s, &divisor)) {
        values[8] = divisor;
        return 1;
    }
    values[0] = product(p.x, 1, n, inverse);
    values[1] = product(p.z, 1, n, inverse);
    values[2] = product(s, 1, n, inverse);
    values[3] = bound(n);
    p = stage1(p, bound(n), s, n, inverse);
    values[4] = product(p.x, 1, n, inverse);
    values[5] = product(p.z, 1, n, inverse);
    _Atomic unsigned stop = 0;
    word_work work = {.stop = &stop};
    values[6] = product(stage2(p, bound(n), s, n, inverse, one, &work), 1, n, inverse);
    values[7] = one;
    return 1;
#else
    (void)n;
    return 0;
#endif
}

int nqs_debug_word_ecm_product(uint64_t a, uint64_t b, uint64_t n, uint64_t *value) {
#if NQS_WORD_ECM
    if (!value || !eligible(n) || b >= n) return 0;
    *value = product(a, b, n, inverse_radix(n));
    return 1;
#else
    (void)a; (void)b; (void)n; (void)value;
    return 0;
#endif
}
