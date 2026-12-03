/* Exact cyclic convolution for the explicitly selected RNS codec. */
#include "internal.h"
#include "rns_basis.h"
#include "../reference_native/reduction.h"

#include <limits.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(ULONG_MAX == UINT64_MAX, "RNS needs GMP word arithmetic");

enum {
    RNS_MIN_COEFFICIENTS = 512,
    RNS_MIN_SHORT_OPERAND = 192,
    RNS_MAX_LENGTH = 8192,
    RNS_MAX_MIXED_LENGTH = 12288,
    RNS_SIZE_COUNT = 14,
    RNS_MIN_WIDTH = 24,
    RNS_SHORT_TRANSFORM_MIN_WIDTH = 33,
    RNS_SHORT_CHILD_WIDTH = 28,
    RNS_MAX_WIDTH = 42,
    RNS_MAX_LIMBS = (RNS_MAX_WIDTH + 7) / 8,
};

typedef __uint128_t double_word;

static bool uses_limb_crt(const polynomial_context *c)
{
    return c->execution == POLYNOMIAL_RNS_MONTGOMERY_CRT_MODE ||
        c->execution == POLYNOMIAL_RNS_SHORT_MONTGOMERY_CRT_MODE ||
        c->execution == POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE;
}

static bool uses_short_child_transforms(const polynomial_context *c)
{
    return c->width == RNS_SHORT_CHILD_WIDTH &&
        c->execution == POLYNOMIAL_RNS_SHORT_MONTGOMERY_CRT_MODE;
}

/* This cubic geometry generates the measured small product shapes. */
static bool uses_late_child_transforms(const polynomial_context *c)
{
    return c->execution == POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE &&
        c->width >= 30 && c->width <= 32 && c->extension == 3 &&
        c->wheel == 4620 && c->block == 480;
}

static size_t late_child_period(size_t left, size_t right, size_t start, size_t stop)
{
    size_t longer = left > right ? left : right;
    size_t shorter = left > right ? right : left;
    if (start == 0) {
        /* A low window needs the whole linear product to avoid wrap. */
        if (longer == 480 && shorter == 480 && stop == 480) return 1024;
        if (longer == 257 && shorter == 225 && stop == 481) return 512;
        if ((longer == 480 && shorter == 162 && stop == 641) ||
            (longer == 481 && shorter == 161 && stop == 480)) return 768;
    }

    /* The last term wraps to shorter - 34 at period 512.
     * These high windows begin at shorter - 1. */
    if (longer == 480 && stop == 480 &&
        (shorter == 225 || shorter == 256 || shorter == 257) &&
        start == shorter - 1) return 512;
    return 0;
}

typedef struct {
    uint64_t value, scaled;
} multiplier;

typedef struct {
    uint64_t prime, negative_inverse, one;
    size_t length;
    multiplier radix_three;
    const multiplier *powers;
    multiplier inverse_length[RNS_SIZE_COUNT];
} transform;

/* Prime and binary length determine every twiddle. Publish complete tables
 * under the mutex and keep their addresses stable until the owner closes. */
struct polynomial_rns_tables {
    pthread_mutex_t lock;
    multiplier *powers[RNS_SIZE_COUNT][sizeof(rns_basis) / sizeof(*rns_basis)];
    uint64_t bytes;
};

polynomial_rns_tables *polynomial_rns_tables_create(void)
{
    polynomial_rns_tables *tables = calloc(1, sizeof(*tables));
    if (tables && pthread_mutex_init(&tables->lock, NULL)) {
        free(tables);
        return NULL;
    }
    return tables;
}

void polynomial_rns_tables_destroy(polynomial_rns_tables *tables)
{
    if (!tables) return;
    for (size_t size = 0; size < RNS_SIZE_COUNT; ++size) {
        for (size_t i = 0; i < sizeof(rns_basis) / sizeof(*rns_basis); ++i) {
            free(tables->powers[size][i]);
        }
    }
    if (pthread_mutex_destroy(&tables->lock)) abort();
    free(tables);
}

uint64_t polynomial_rns_tables_bytes(const polynomial_rns_tables *tables)
{
    return tables ? sizeof(*tables) + tables->bytes : 0;
}

int polynomial_bind_rns_tables(polynomial_context *c, polynomial_rns_tables *tables)
{
    if (!c) return POLYNOMIAL_INVALID;
    if (atomic_exchange(&c->busy, 1)) return POLYNOMIAL_BUSY;
    int status = c->rns ? POLYNOMIAL_INVALID : POLYNOMIAL_OK;
    if (status == POLYNOMIAL_OK) c->rns_tables = tables;
    atomic_store(&c->busy, 0);
    return status;
}

/* Shoup multiplication uses the high word of x times the scaled twiddle
 * to estimate the quotient. For p < 2^62 this trails by at most one,
 * leaving the remainder in [0,2p) between butterfly passes. */
static inline uint64_t multiply_constant(uint64_t x, multiplier y, uint64_t prime)
{
    uint64_t quotient = (double_word)x * y.scaled >> 64;
    return x * y.value - quotient * prime;
}

static inline uint64_t reduce_once(uint64_t n, uint64_t bound)
{
    return n >= bound ? n - bound : n;
}

static inline uint64_t montgomery_product(uint64_t x, uint64_t y,
                                          const transform *plan)
{
    uint64_t prime = plan->prime;
    double_word product = (double_word)reduce_once(x, prime) * reduce_once(y, prime);
    uint64_t correction = (uint64_t)product * plan->negative_inverse;
    /* The sum fits since p is below one quarter of the word radix. */
    uint64_t result = (product + (double_word)correction * prime) >> 64;
    return reduce_once(result, prime);
}

static multiplier constant_multiplier(uint64_t x, uint64_t prime)
{
    return (multiplier){x, ((double_word)x << 64) / prime};
}

static uint64_t power_mod(uint64_t x, uint64_t exponent, uint64_t prime)
{
    uint64_t value = 1;
    while (exponent) {
        if (exponent & 1) {
            value = (double_word)value * x % prime;
        }
        exponent >>= 1;
        x = (double_word)x * x % prime;
    }
    return value;
}

static multiplier *create_powers(polynomial_context *c, size_t index, size_t length)
{
    multiplier *powers = polynomial_allocate(c, length / 2, sizeof(*powers));
    if (!powers) return NULL;
    uint64_t prime = rns_basis[index][0];
    uint64_t root = power_mod(rns_basis[index][1], RNS_ROOT_ORDER / length, prime);
    multiplier forward_step = constant_multiplier(root, prime);
    uint64_t forward = 1;
    for (size_t i = 0; i < length / 2; ++i) {
        powers[i] = constant_multiplier(forward, prime);
        forward = reduce_once(multiply_constant(forward, forward_step, prime), prime);
    }
    return powers;
}

static const multiplier *transform_powers(polynomial_context *c, size_t index, size_t length)
{
    polynomial_rns_tables *tables = c->rns_tables;
    if (!tables) return create_powers(c, index, length);

    if (pthread_mutex_lock(&tables->lock)) {
        c->error = POLYNOMIAL_INVALID;
        return NULL;
    }
    size_t size = __builtin_ctzl(length);
    multiplier *powers = tables->powers[size][index];
    if (!powers) {
        /* A single table is a bounded allocation interval. No polling or
         * foreign callback runs while holding the publication mutex. */
        powers = create_powers(c, index, length);
        if (powers) {
            tables->powers[size][index] = powers;
            tables->bytes += length / 2 * sizeof(*powers);
        }
    }
    if (pthread_mutex_unlock(&tables->lock)) abort();
    return powers;
}

static int initialize(polynomial_context *c, transform *plan, size_t index, size_t length)
{
    plan->powers = transform_powers(c, index, length);
    if (!plan->powers) return c->error;
    uint64_t prime = rns_basis[index][0];
    uint64_t root = rns_basis[index][1];
    uint64_t inverse = 1;
    for (unsigned step = 0; step < 6; ++step) {
        inverse *= 2 - prime * inverse;
    }
    plan->prime = prime;
    plan->negative_inverse = -inverse;
    plan->one = ((double_word)1 << 64) % prime;
    plan->length = length;

    uint64_t cube = power_mod(root, RNS_ROOT_ORDER / 3, prime);
    uint64_t square = (double_word)cube * cube % prime;
    uint64_t diff = reduce_once(cube + prime - square, prime);
    plan->radix_three = constant_multiplier((diff + (diff & 1) * prime) / 2, prime);

    /* The inputs and pointwise products are in a Montgomery domain.
     * Combine inverse scaling and the domain conversion at publication. */
    uint64_t inverse_scale = power_mod(plan->one, prime - 2, prime);
    for (size_t size = 1, i = 0; size <= length; size *= 2, ++i) {
        plan->inverse_length[i] = constant_multiplier(inverse_scale, prime);
        /* Divide by two modulo the odd prime for the next size. */
        inverse_scale = (inverse_scale + (inverse_scale & 1) * prime) / 2;
    }
    return POLYNOMIAL_OK;
}

/* The radix-2 Cooley-Tukey forward transform uses decimation in
 * frequency. Its paired inverse consumes the same bit-reversed
 * frequency order, so pointwise multiplication needs no permutation. */
static void forward(uint64_t *values, size_t length, const transform *plan)
{
    uint64_t prime = plan->prime, twice = 2 * prime;
    for (size_t size = length; size > 1; size /= 2) {
        size_t stride = plan->length / size, half = size / 2;
        for (size_t start = 0; start < length; start += size) {
            /* The first twiddle is one. Keep the same lazy range. */
            uint64_t first = values[start], middle = values[start + half];
            values[start] = reduce_once(first + middle, twice);
            values[start + half] = reduce_once(first + twice - middle, twice);
            for (size_t j = 1; j < half; ++j) {
                uint64_t *left = values + start + j, *right = left + half;
                uint64_t even = *left, odd = *right;
                *left = reduce_once(even + odd, twice);
                *right = multiply_constant(even + twice - odd,
                                           plan->powers[j * stride], prime);
            }
        }
    }
}

/* For a nonzero index j, w^(-j) is -w^(L/2-j). The scaled
 * constant for p-x is UINT64_MAX-floor(2^64*x/p). */
static inline multiplier inverse_twiddle(const transform *plan, size_t exponent)
{
    multiplier pair = plan->powers[plan->length / 2 - exponent];
    pair.value = plan->prime - pair.value;
    pair.scaled = ~pair.scaled;
    return pair;
}

static void backward(uint64_t *values, size_t length, const transform *plan)
{
    uint64_t prime = plan->prime, twice = 2 * prime;
    for (size_t size = 2; size <= length; size *= 2) {
        size_t stride = plan->length / size, half = size / 2;
        for (size_t start = 0; start < length; start += size) {
            uint64_t first = values[start], middle = values[start + half];
            values[start] = reduce_once(first + middle, twice);
            values[start + half] = reduce_once(first + twice - middle, twice);
            for (size_t j = 1; j < half; ++j) {
                uint64_t *left = values + start + j, *right = left + half;
                uint64_t even = *left;
                multiplier pair = inverse_twiddle(plan, j * stride);
                uint64_t odd = multiply_constant(*right, pair, prime);
                *left = reduce_once(even + odd, twice);
                *right = reduce_once(even + twice - odd, twice);
            }
        }
    }
}

/* Fixed-size codelets fuse two Cooley-Tukey stages in registers. They
 * use the same twiddles, bit-reversed ordering and redundant residues
 * as the independent radix-two path. */
static inline void forward_codelet(uint64_t *values, size_t quarter,
                                   size_t index, size_t stride,
                                   const transform *plan, bool first)
{
    uint64_t prime = plan->prime, twice = 2 * prime;
    uint64_t a = values[index], b = values[index + quarter];
    uint64_t c = values[index + 2 * quarter], d = values[index + 3 * quarter];

    uint64_t even_sum = reduce_once(a + c, twice);
    uint64_t odd_sum = reduce_once(b + d, twice);
    uint64_t even_diff = a + twice - c;
    uint64_t odd_diff = multiply_constant(b + twice - d,
                                   plan->powers[(index + quarter) * stride], prime);
    if (first) even_diff = reduce_once(even_diff, twice);
    else even_diff = multiply_constant(even_diff, plan->powers[index * stride], prime);

    uint64_t top = even_sum + twice - odd_sum;
    uint64_t bottom = even_diff + twice - odd_diff;
    if (first) {
        top = reduce_once(top, twice);
        bottom = reduce_once(bottom, twice);
    } else {
        multiplier pair = plan->powers[2 * index * stride];
        top = multiply_constant(top, pair, prime);
        bottom = multiply_constant(bottom, pair, prime);
    }
    values[index] = reduce_once(even_sum + odd_sum, twice);
    values[index + quarter] = top;
    values[index + 2 * quarter] = reduce_once(even_diff + odd_diff, twice);
    values[index + 3 * quarter] = bottom;
}

static inline void backward_codelet(uint64_t *values, size_t quarter,
                                    size_t index, size_t stride,
                                    const transform *plan, bool first)
{
    uint64_t prime = plan->prime, twice = 2 * prime;
    uint64_t a = values[index], b = values[index + quarter];
    uint64_t c = values[index + 2 * quarter], d = values[index + 3 * quarter];

    if (!first) {
        multiplier pair = inverse_twiddle(plan, 2 * index * stride);
        b = multiply_constant(b, pair, prime);
        d = multiply_constant(d, pair, prime);
    }
    uint64_t first_sum = reduce_once(a + b, twice);
    uint64_t second_sum = reduce_once(c + d, twice);
    uint64_t first_diff = reduce_once(a + twice - b, twice);
    uint64_t second_diff = reduce_once(c + twice - d, twice);

    if (!first) second_sum = multiply_constant(second_sum, inverse_twiddle(plan, index * stride), prime);
    second_diff = multiply_constant(second_diff, inverse_twiddle(plan, (index + quarter) * stride), prime);

    values[index] = reduce_once(first_sum + second_sum, twice);
    values[index + quarter] = reduce_once(first_diff + second_diff, twice);
    values[index + 2 * quarter] = reduce_once(first_sum + twice - second_sum, twice);
    values[index + 3 * quarter] = reduce_once(first_diff + twice - second_diff, twice);
}

static void forward_fused(uint64_t *values, size_t length, const transform *plan)
{
    size_t size = length;
    for (; size >= 4; size /= 4) {
        size_t quarter = size / 4, stride = plan->length / size;
        for (size_t start = 0; start < length; start += size) {
            forward_codelet(values + start, quarter, 0, stride, plan, true);
            for (size_t i = 1; i < quarter; ++i) {
                forward_codelet(values + start, quarter, i, stride, plan, false);
            }
        }
    }
    if (size == 2) {
        uint64_t twice = 2 * plan->prime;
        for (size_t start = 0; start < length; start += 2) {
            uint64_t a = values[start], b = values[start + 1];
            values[start] = reduce_once(a + b, twice);
            values[start + 1] = reduce_once(a + twice - b, twice);
        }
    }
}

static void backward_fused(uint64_t *values, size_t length, const transform *plan)
{
    size_t size = 2;
    for (; size <= length / 2; size *= 4) {
        size_t quarter = size / 2, stride = plan->length / (2 * size);
        for (size_t start = 0; start < length; start += 2 * size) {
            backward_codelet(values + start, quarter, 0, stride, plan, true);
            for (size_t i = 1; i < quarter; ++i) {
                backward_codelet(values + start, quarter, i, stride, plan, false);
            }
        }
    }
    if (size == length) {
        uint64_t prime = plan->prime, twice = 2 * prime;
        size_t half = size / 2, stride = plan->length / size;
        uint64_t a = values[0], b = values[half];
        values[0] = reduce_once(a + b, twice);
        values[half] = reduce_once(a + twice - b, twice);
        for (size_t i = 1; i < half; ++i) {
            a = values[i];
            b = multiply_constant(values[i + half], inverse_twiddle(plan, i * stride), prime);
            values[i] = reduce_once(a + b, twice);
            values[i + half] = reduce_once(a + twice - b, twice);
        }
    }
}

typedef void (*transform_pass)(uint64_t *, size_t, const transform *);

static void convolution(uint64_t *left, uint64_t *right, size_t length,
                        const transform *plan, transform_pass forward_pass,
                        transform_pass backward_pass)
{
    uint64_t prime = plan->prime;
    forward_pass(left, length, plan);
    forward_pass(right, length, plan);
    for (size_t i = 0; i < length; ++i) {
        left[i] = montgomery_product(left[i], right[i], plan);
    }
    backward_pass(left, length, plan);
    multiplier scaling = plan->inverse_length[__builtin_ctzl(length)];
    for (size_t i = 0; i < length; ++i) {
        left[i] = reduce_once(multiply_constant(left[i], scaling, prime), prime);
    }
}

static void radix_three(uint64_t *values, size_t row, const transform *plan,
                         bool inverse)
{
    uint64_t p = plan->prime;
    for (size_t j = 0; j < row; ++j) {
        uint64_t a = reduce_once(values[j], p);
        uint64_t b = reduce_once(values[row + j], p);
        uint64_t c = reduce_once(values[2 * row + j], p);
        /* For a primitive cube root w, w+w^2=-1. The other two
         * outputs share a-(b+c)/2 and add or subtract (b-c)(w-w^2)/2. */
        uint64_t sum = reduce_once(b + c, p);
        uint64_t half = (sum + (sum & 1) * p) / 2;
        uint64_t even = reduce_once(a + p - half, p);
        uint64_t diff = reduce_once(b + p - c, p);
        uint64_t odd = reduce_once(multiply_constant(diff, plan->radix_three, p), p);

        values[j] = reduce_once(a + sum, p);
        uint64_t plus = reduce_once(even + odd, p);
        uint64_t minus = reduce_once(even + p - odd, p);
        values[row + j] = inverse ? minus : plus;
        values[2 * row + j] = inverse ? plus : minus;
    }
}

/* Good-Thomas uses CRT on the indices here. The coprime factors 3
 * and row give a product-group layout and remove the twiddle factors
 * between the radix-three and binary passes. */
static size_t mixed_index(size_t coefficient, size_t row)
{
    /* Input coordinates are the two residue classes. Output frequencies
     * stay in their matching product-group order until inversion. */
    return (coefficient % 3) * row + (coefficient & (row - 1));
}

static void mixed_convolution(uint64_t *left, uint64_t *right, size_t row,
                              const transform *plan, transform_pass forward_pass,
                              transform_pass backward_pass)
{
    uint64_t p = plan->prime;
    size_t length = 3 * row;
    for (size_t offset = 0; offset < length; offset += row) {
        forward_pass(left + offset, row, plan);
        forward_pass(right + offset, row, plan);
    }
    radix_three(left, row, plan, false);
    radix_three(right, row, plan, false);
    for (size_t i = 0; i < length; ++i) {
        left[i] = montgomery_product(left[i], right[i], plan);
    }
    radix_three(left, row, plan, true);
    for (size_t offset = 0; offset < length; offset += row) {
        backward_pass(left + offset, row, plan);
    }

    /* Divide the ordinary inverse scale by three modulo p. Every mixed
     * prime is 1 mod 3 and below a quarter of the word radix. */
    uint64_t value = plan->inverse_length[__builtin_ctzl(row)].value;
    uint64_t correction = (3 - value % 3) % 3;
    multiplier scaling = constant_multiplier((value + correction * p) / 3, p);
    for (size_t i = 0; i < length; ++i) {
        left[i] = reduce_once(multiply_constant(left[i], scaling, p), p);
    }
}

typedef struct {
    transform ntt;
    multiplier weight_conversion;
    multiplier input_radix[RNS_MAX_LIMBS];
    uint64_t reciprocal_high, reciprocal_low;
    mpz_t coefficient;
} basis_prime;

typedef struct {
    ref_modulus modulus;
    mp_limb_t *accumulated;
    mp_limb_t correction[RNS_MAX_LIMBS];
    mp_limb_t weights[sizeof(rns_basis) / sizeof(*rns_basis)][RNS_MAX_LIMBS];
} rns_limb_crt;

struct polynomial_rns {
    size_t count, length;
    uint64_t *left, *right;
    double_word *scaled;
    rns_limb_crt *crt;
    mpz_t product;
    basis_prime plans[sizeof(rns_basis) / sizeof(*rns_basis)];
};

static void destroy(struct polynomial_rns *rns, bool shared_tables)
{
    if (!rns) return;
    for (size_t i = 0; i < rns->count; ++i) {
        if (!shared_tables) free((void *)rns->plans[i].ntt.powers);
        mpz_clear(rns->plans[i].coefficient);
    }
    mpz_clear(rns->product);
    free(rns->left);
    free(rns->right);
    free(rns->scaled);
    if (rns->crt) {
        free(rns->crt->accumulated);
        free(rns->crt);
    }
    free(rns);
}

void polynomial_rns_release(polynomial_context *c)
{
    destroy(c->rns, c->rns_tables != NULL);
    c->rns = NULL;
}

uint64_t polynomial_rns_bytes(const polynomial_context *c)
{
    const struct polynomial_rns *rns = c->rns;
    if (!rns) return 0;
    uint64_t total = sizeof(*rns) + rns->length *
        (2 * sizeof(uint64_t) + sizeof(double_word));
    total += (uint64_t)rns->product[0]._mp_alloc * sizeof(mp_limb_t);
    if (rns->crt) {
        total += sizeof(*rns->crt) +
            rns->length * (rns->crt->modulus.size + 2) * sizeof(mp_limb_t);
    }
    for (size_t i = 0; i < rns->count; ++i) {
        total += (uint64_t)rns->plans[i].coefficient[0]._mp_alloc * sizeof(mp_limb_t);
        if (!c->rns_tables) total += rns->plans[i].ntt.length / 2 * sizeof(multiplier);
    }
    return total;
}

/* Store a reduced CRT coefficient times R. The page of output
 * accumulators is private to this continuation, like the transform arrays. */
static void crt_montgomery_coefficient(mp_limb_t *out, mpz_ptr value,
                                      mpz_srcptr n, size_t limbs)
{
    mpz_mul_2exp(value, value, limbs * GMP_NUMB_BITS);
    mpz_mod(value, value, n);
    size_t used = mpz_size(value);
    if (used) memcpy(out, mpz_limbs_read(value), used * sizeof(*out));
    memset(out + used, 0, (limbs - used) * sizeof(*out));
}

static void crt_add_weight(mp_limb_t *out, const mp_limb_t *coefficient,
                           size_t limbs, uint64_t weight)
{
    mp_limb_t carry = mpn_addmul_1(out, coefficient, limbs, weight);
    mp_limb_t high = out[limbs] + carry;
    out[limbs + 1] += high < out[limbs];
    out[limbs] = high;
}

static void crt_reduce(mpz_ptr out, const mp_limb_t *words, const ref_modulus *mod)
{
    /* Each prime contributes less than N * 2^62. The correction
     * weight is at most the basis size. With the admitted modulus
     * widths their sum is below N * R and a single subtraction
     * canonicalizes the Montgomery quotient. */
    size_t limbs = mod->size;
    mp_limb_t product[2 * RNS_MAX_LIMBS + 1] = {0};
    memcpy(product, words, (limbs + 2) * sizeof(*words));
    ref_reduce_product(product, mod);
    mp_limb_t *value = product + limbs;
    if (product[2 * limbs] || mpn_cmp(value, mod->n.limb, limbs) >= 0) {
        mpn_sub_n(value, value, mod->n.limb, limbs);
    }
    while (limbs && !value[limbs - 1]) --limbs;
    if (limbs) {
        memcpy(mpz_limbs_write(out, limbs), value, limbs * sizeof(*value));
        mpz_limbs_finish(out, limbs);
    } else {
        mpz_set_ui(out, 0);
    }
}

static int prepare(polynomial_context *c, size_t length)
{
    polynomial_rns_release(c);
    struct polynomial_rns *rns = polynomial_allocate(c, 1, sizeof(*rns));
    if (!rns) return c->error;
    mpz_init(rns->product);
    rns->length = length;
    rns->left = polynomial_allocate(c, length, sizeof(*rns->left));
    rns->right = polynomial_allocate(c, length, sizeof(*rns->right));
    rns->scaled = polynomial_allocate(c, length, sizeof(*rns->scaled));
    if (c->error) goto done;
    if (uses_limb_crt(c)) {
        rns->crt = polynomial_allocate(c, 1, sizeof(*rns->crt));
        if (!rns->crt) goto done;
        size_t limbs = mpz_size(c->n);
        if (limbs < 3 || limbs > RNS_MAX_LIMBS || !ref_modulus_init(&rns->crt->modulus, c->n)) {
            c->error = POLYNOMIAL_INVALID;
            goto done;
        }
        rns->crt->accumulated = polynomial_allocate(c, length * (limbs + 2), sizeof(mp_limb_t));
        if (c->error) goto done;
    }

    mpz_t bound, partial;
    mpz_inits(bound, partial, NULL);
    /* At most 8192 pairs contribute to each cyclic coefficient. Four
     * times this upper bound leaves room for exact fixed-point CRT. */
    mpz_mul_ui(bound, c->coefficient_square, 4 * RNS_MAX_LENGTH);
    mpz_set_ui(rns->product, 1);
    size_t count = 0;
    while (mpz_cmp(rns->product, bound) <= 0) {
        if (count == sizeof(rns_basis) / sizeof(*rns_basis)) {
            c->error = POLYNOMIAL_INVALID;
            break;
        }
        mpz_mul_ui(rns->product, rns->product, rns_basis[count++][0]);
    }

    /* A mixed period uses three rows of one binary transform. The same
     * table must also cover every shorter eligible pure binary period. */
    size_t table = 1;
    while (table <= length / 2) table *= 2;
    for (size_t i = 0; i < count; ++i) {
        if (polynomial_check(c)) break;
        uint64_t prime = rns_basis[i][0];
        basis_prime *plan = &rns->plans[i];
        mpz_init(plan->coefficient);
        ++rns->count;
        if (initialize(c, &plan->ntt, i, table)) break;
        uint64_t power = plan->ntt.one;
        for (size_t j = 0; j < (c->width + 7) / 8; ++j) {
            plan->input_radix[j] = constant_multiplier(power, prime);
            power = reduce_once(
                multiply_constant(power, plan->input_radix[0], prime), prime);
        }
        mpz_divexact_ui(partial, rns->product, prime);
        uint64_t inverse = power_mod(mpz_fdiv_ui(partial, prime), prime - 2, prime);
        plan->weight_conversion = constant_multiplier(inverse, prime);

        /* For odd prime, floor((2^128-1)/p) equals floor(2^128/p). */
        double_word reciprocal = ~(double_word)0 / prime;
        plan->reciprocal_high = reciprocal >> 64;
        plan->reciprocal_low = (uint64_t)reciprocal;
        if (rns->crt) {
            crt_montgomery_coefficient(rns->crt->weights[i], partial, c->n,
                                       rns->crt->modulus.size);
        } else {
            mpz_mod(plan->coefficient, partial, c->n);
        }
    }
    if (!c->error && rns->crt) {
        /* Use -P mod N so every word accumulation stays nonnegative. */
        mpz_neg(partial, rns->product);
        crt_montgomery_coefficient(rns->crt->correction, partial, c->n,
                                   rns->crt->modulus.size);
    }
    mpz_mod(rns->product, rns->product, c->n);
    mpz_clears(bound, partial, NULL);
done:
    if (c->error) destroy(rns, c->rns_tables != NULL);
    else c->rns = rns;
    return c->error;
}

/* For a canonical coefficient with base-2^64 limbs, weighting limb j
 * by 2^(64*(j+1)) maps directly into the Montgomery domain. The two
 * lazy summands are each below 2*p and fit in a word since p < 2^62. */
static inline uint64_t project(mpz_srcptr value, const basis_prime *plan)
{
    size_t size = mpz_size(value);
    mp_srcptr limbs = mpz_limbs_read(value);
    uint64_t prime = plan->ntt.prime, reduced = 0;
    for (size_t j = 0; j < size; ++j) {
        uint64_t term = multiply_constant(limbs[j], plan->input_radix[j], prime);
        reduced = reduce_once(reduced + term, 2 * prime);
    }
    return reduced;
}

static int check_coefficients(polynomial_context *c, const polynomial_poly *input)
{
    for (size_t i = 0; i < input->length; ++i) {
        if (mpz_sgn(input->v[i]) < 0 || mpz_cmp(input->v[i], c->n) >= 0)
            return c->error = POLYNOMIAL_INVALID;
    }
    return POLYNOMIAL_OK;
}

size_t polynomial_rns_period(const polynomial_context *c, const polynomial_poly *a, const polynomial_poly *b,
                     size_t start, size_t stop, size_t full)
{
    /* One long operand is enough for the transform to compete with
     * asymmetric packing. Keep smaller products on the packed path. */
    if (!c->begun || !c->options.decode_window || c->options.packing ||
        c->width < RNS_MIN_WIDTH || c->width > RNS_MAX_WIDTH) {
        return 0;
    }

    /* The length-384 product wraps only into slots 0 through 127
     * of a 256-term cyclic convolution. This slice is common in scaled
     * tree descent, where a wide modulus makes packing more expensive. */
    if (start == 128 && stop == 256 && full == 384 &&
        (c->width >= RNS_SHORT_TRANSFORM_MIN_WIDTH || uses_short_child_transforms(c) ||
         uses_late_child_transforms(c)) &&
        ((a->length == 256 && b->length == 129) ||
         (a->length == 129 && b->length == 256))) {
        return 256;
    }

    if (uses_short_child_transforms(c)) {
        /* The low window needs the entire 849-term product to fit without wrap. */
        if (a->length == 425 && b->length == 425 && start == 0 && stop == 425) {
            return 1024;
        }

        /* The 766-term product wraps only into slots 0 through 253. */
        if (start == 255 && stop == 511 &&
            ((a->length == 256 && b->length == 511) ||
             (a->length == 511 && b->length == 256))) {
            return 512;
        }
    }

    if (uses_late_child_transforms(c)) {
        size_t period = late_child_period(a->length, b->length, start, stop);
        if (period) return period;
    }

    /* The quadratic tree creates balanced medium products. The usual
     * cyclic bounds still prove each requested window. */
    bool quadratic_medium = c->extension == POLYNOMIAL_SQUARE_13 &&
        c->width >= 33 && c->width <= 34 &&
        a->length >= 440 && a->length <= 481 &&
        b->length >= 440 && b->length <= 481;
    if (a->length < RNS_MIN_SHORT_OPERAND || b->length < RNS_MIN_SHORT_OPERAND ||
        (!quadratic_medium && a->length < RNS_MIN_COEFFICIENTS &&
         b->length < RNS_MIN_COEFFICIENTS) ||
        a->length > RNS_MAX_LENGTH || b->length > RNS_MAX_LENGTH ||
        start >= stop || stop > full) {
        return 0;
    }

    size_t needed = full - start;
    if (needed < stop) needed = stop;
    if (needed < a->length) needed = a->length;
    if (needed < b->length) needed = b->length;

    /* Satisfy both operand lengths and keep any wrapped terms below start.
     * A three-row period can fit a window that needs the next binary size. */
    size_t period = 1;
    while (period < needed) period *= 2;
    size_t mixed = 3 * (period / 4);
    if (mixed >= needed && mixed <= RNS_MAX_MIXED_LENGTH) return mixed;
    /* A full product fits without wrap when the binary period contains
     * every coefficient. Admit at most one quarter padding in that case. */
    if (period <= RNS_MAX_LENGTH &&
        (period < full || 4 * period <= 5 * needed)) return period;
    return 0;
}

size_t polynomial_rns_monic_period(const polynomial_context *c, const polynomial_poly *a,
                           const polynomial_poly *b, size_t length)
{
    if (!c->begun || !c->options.decode_window || c->options.packing ||
        c->width < RNS_MIN_WIDTH || c->width > RNS_MAX_WIDTH) {
        return 0;
    }

    /* These balanced tree nodes justify smaller transforms at the measured widths. */
    if ((a->length <= RNS_MIN_COEFFICIENTS || b->length <= RNS_MIN_COEFFICIENTS) &&
        ((c->width < RNS_SHORT_TRANSFORM_MIN_WIDTH && !uses_short_child_transforms(c) &&
          !(a->length == 129 && uses_late_child_transforms(c))) ||
         a->length != b->length ||
         (a->length != 129 && a->length != 257))) {
        return 0;
    }

    /* Removing the leading coefficient of each operand shortens their
     * lower product by two. Only dispatch when that saves a transform size. */
    size_t period = length - 1;
    if (period & (period - 1)) --period;
    if ((period & (period - 1)) || period > RNS_MAX_LENGTH ||
        mpz_cmp_ui(a->v[a->length - 1], 1) != 0 ||
        mpz_cmp_ui(b->v[b->length - 1], 1) != 0) {
        return 0;
    }
    return period;
}

static int add_monic_tail(polynomial_context *c, polynomial_poly *out, const polynomial_poly *tail,
                           size_t offset)
{
    for (size_t first = 0; first < tail->length; first += 128) {
        if (polynomial_check(c)) return c->error;
        size_t end = first + 128;
        if (end > tail->length) end = tail->length;
        for (size_t i = first; i < end; ++i) {
            mpz_ptr target = out->v[offset + i];
            mpz_add(target, target, tail->v[i]);
            if (mpz_cmp(target, c->n) >= 0) mpz_sub(target, target, c->n);
        }
        c->counts[C_WORK] += end - first;
    }
    return POLYNOMIAL_OK;
}

int polynomial_rns_monic(polynomial_context *c, polynomial_poly *out, const polynomial_poly *a,
                  const polynomial_poly *b, size_t period)
{
    polynomial_poly left = {.v = a->v, .length = a->length - 1};
    polynomial_poly right = {.v = b->v, .length = b->length - 1};
    size_t low = left.length + right.length - 1;
    if (polynomial_resize(c, out, low + 2) ||
        polynomial_rns_window(c, out, &left, &right, 0, low, period)) {
        return c->error;
    }

    /* Add the shifted lower operands and the product of the two leading
     * ones. All intermediate sums here are below twice the modulus. */
    out->length = low + 2;
    mpz_set_ui(out->v[low], 0);
    mpz_set_ui(out->v[low + 1], 1);
    c->counts[C_WORK] += 2;
    if (add_monic_tail(c, out, &left, right.length) ||
        add_monic_tail(c, out, &right, left.length)) {
        return c->error;
    }
    return POLYNOMIAL_OK;
}

static inline uint64_t crt_weight(double_word *scaled, uint64_t residue,
                                  const basis_prime *plan)
{
    uint64_t prime = plan->ntt.prime;
    uint64_t weight = reduce_once(
        multiply_constant(residue, plan->weight_conversion, prime), prime);
    *scaled += weight * plan->reciprocal_high +
        ((double_word)weight * plan->reciprocal_low >> 64);
    return weight;
}

/* Project coefficients into several word-prime fields, convolve within
 * each field, then reconstruct only the requested coefficients via CRT.
 * This coefficient CRT is separate from the Good-Thomas index mapping. */
int polynomial_rns_window(polynomial_context *c, polynomial_poly *out, const polynomial_poly *a,
                  const polynomial_poly *b, size_t start, size_t stop, size_t length)
{
    if (check_coefficients(c, a) || check_coefficients(c, b) ||
        polynomial_resize(c, out, stop - start)) return c->error;
    bool limb_crt = uses_limb_crt(c);
    if (!c->rns || c->rns->length < length || (c->rns->crt != NULL) != limb_crt) {
        /* Reserve the continuation's enclosing binary size and grow if a
         * larger mixed period is requested. Smaller periods share tables. */
        size_t capacity = 1;
        while (capacity < c->degree) capacity *= 2;
        if (capacity < length) capacity = length;
        if (prepare(c, capacity)) return c->error;
    }
    struct polynomial_rns *rns = c->rns;
    const bool fused = c->execution == POLYNOMIAL_RNS_RADIX4_MODE;
    transform_pass forward_pass = fused ? forward_fused : forward;
    transform_pass backward_pass = fused ? backward_fused : backward;
    bool mixed = (length & (length - 1)) != 0;
    size_t row = mixed ? length / 3 : length;
    size_t limbs = limb_crt ? rns->crt->modulus.size : 0;
    size_t pitch = limbs + 2;
    /* Including 1/4 in Q64 makes extracting the integer part exact.
     * The true coefficient is at most P/4. Each truncated reciprocal
     * contributes less than two units of error at the Q64 scale. */
    if (limb_crt) {
        memset(rns->crt->accumulated, 0, out->length * pitch * sizeof(mp_limb_t));
        for (size_t j = 0; j < out->length; ++j) {
            rns->scaled[j] = UINT64_C(1) << 62;
        }
    } else {
        for (size_t j = 0; j < out->length; ++j) {
            mpz_set_ui(out->v[j], 0);
            rns->scaled[j] = UINT64_C(1) << 62;
        }
    }
    for (size_t i = 0; i < rns->count; ++i) {
        if (polynomial_check(c)) return c->error;
        const basis_prime *plan = &rns->plans[i];
        uint64_t *left = rns->left, *right = rns->right;
        if (mixed) {
            memset(left, 0, length * sizeof(*left));
            memset(right, 0, length * sizeof(*right));
            for (size_t j = 0; j < a->length; ++j) {
                left[mixed_index(j, row)] = project(a->v[j], plan);
            }
            for (size_t j = 0; j < b->length; ++j) {
                right[mixed_index(j, row)] = project(b->v[j], plan);
            }
            mixed_convolution(left, right, row, &plan->ntt, forward_pass, backward_pass);
        } else {
            for (size_t j = 0; j < a->length; ++j) left[j] = project(a->v[j], plan);
            for (size_t j = 0; j < b->length; ++j) right[j] = project(b->v[j], plan);
            memset(left + a->length, 0, (length - a->length) * sizeof(*left));
            memset(right + b->length, 0, (length - b->length) * sizeof(*right));
            convolution(left, right, length, &plan->ntt, forward_pass, backward_pass);
        }

        if (limb_crt) {
            for (size_t j = start; j < stop; ++j) {
                size_t index = mixed ? mixed_index(j, row) : j;
                uint64_t weight = crt_weight(&rns->scaled[j - start], left[index], plan);
                crt_add_weight(rns->crt->accumulated + (j - start) * pitch,
                               rns->crt->weights[i], limbs, weight);
            }
        } else {
            for (size_t j = start; j < stop; ++j) {
                size_t index = mixed ? mixed_index(j, row) : j;
                uint64_t weight = crt_weight(&rns->scaled[j - start], left[index], plan);
                mpz_addmul_ui(out->v[j - start], plan->coefficient, weight);
            }
        }
        /* Count three passes of each binary butterfly and, for a mixed
         * period, three passes of each radix-three butterfly. */
        size_t butterflies = 3 * (length / 2) * __builtin_ctzl(row);
        if (mixed) butterflies += 3 * row;
        c->counts[C_RNS_BUTTERFLIES] += butterflies;
        c->counts[C_WORK] += butterflies + a->length + b->length + stop - start;
    }
    if (polynomial_check(c)) return c->error;
    if (limb_crt) {
        for (size_t j = 0; j < out->length; ++j) {
            mp_limb_t *words = rns->crt->accumulated + j * pitch;
            crt_add_weight(words, rns->crt->correction, limbs, (uint64_t)(rns->scaled[j] >> 64));
            crt_reduce(out->v[j], words, &rns->crt->modulus);
        }
    } else {
        for (size_t j = 0; j < out->length; ++j) {
            mpz_submul_ui(out->v[j], rns->product, (uint64_t)(rns->scaled[j] >> 64));
            mpz_mod(out->v[j], out->v[j], c->n);
        }
    }
    c->counts[C_RNS_PRODUCTS]++;
    return POLYNOMIAL_OK;
}
