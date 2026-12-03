#include "curve.h"
#include "chain.h"

#include <string.h>

_Static_assert(sizeof(unsigned long) >= sizeof(uint64_t),
               "reference ECM requires 64-bit unsigned long");

static void complete(ref_batch *c, bool factor, unsigned stage)
{
    c->progress.saturated += c->saturated;
    if (factor) {
        if (mpz_cmp_ui(c->factor, 1) <= 0 || mpz_cmp(c->factor, c->n) >= 0 ||
            !mpz_divisible_p(c->n, c->factor)) {
            c->status = REF_ECM_ERROR;
            return;
        }
        c->progress.outcome_curve = c->progress.completed;
        c->progress.factor_stage = stage;
        c->status = REF_ECM_FACTOR;
    }

    if (++c->progress.completed == c->curve_count && !factor) {
        c->status = REF_ECM_MISS;
    }
    if (c->status == REF_ECM_MORE) {
        c->phase = c->source ? REF_SETUP_SOURCE : REF_SETUP;
#ifdef REF_WITH_POLYNOMIAL
        if (c->translated_source) {
            c->phase = REF_SETUP_SOURCE;
        }
#endif
    }
}

static bool setup_gcd(ref_batch *c, mpz_srcptr value)
{
    mpz_gcd(c->factor, value, c->n);
    if (mpz_cmp_ui(c->factor, 1) == 0) {
        return false;
    }

    c->saturated = mpz_cmp(c->factor, c->n) == 0;
    complete(c, !c->saturated, 0);
    return true;
}

static void start_one(ref_batch *c)
{
    c->position = c->group_start = 0;
    c->phase = REF_ONE;
}

static bool record_curve_guard(ref_batch *c)
{
    if (mpz_cmp(c->factor, c->n) == 0) {
        c->saturated = true;
    } else if (mpz_cmp_ui(c->factor, 1) > 0) {
        c->saturated = false;
        complete(c, true, 0);
        return true;
    }
    return false;
}

static bool square_guard(ref_batch *c, mpz_srcptr value)
{
    mpz_gcd(c->factor, value, c->n);
    return record_curve_guard(c);
}

static bool encoded_guard(ref_batch *c, const ref_residue *value)
{
    ref_gcd(c->factor, value, c->n, &c->mod);
    return record_curve_guard(c);
}

static void setup_mapped(ref_batch *c)
{
    c->a24.dyadic_numerator = 0;
    c->saturated = c->direct = false;

    /* Check the discriminant's two factors separately. A saturated scale
     * can coexist with a proper divisor in another guard. */
    ref_residue delta;
    ref_sub(&delta, &c->a24.encoded, &c->mod.one, &c->mod);
    if (encoded_guard(c, &c->point.z) || encoded_guard(c, &c->point.x) ||
        encoded_guard(c, &c->a24.encoded) || encoded_guard(c, &delta)) {
        return;
    }
    if (c->saturated) {
        complete(c, false, 0);
    } else {
        start_one(c);
    }
}

#ifdef REF_WITH_POLYNOMIAL
static void setup_translated(ref_batch *c, mpz_srcptr x, mpz_srcptr z,
                             mpz_srcptr alpha, mpz_srcptr beta)
{
    if (!ref_mapped_valid(c->n, x, z, alpha) || mpz_sgn(beta) < 0 ||
        mpz_cmp(beta, c->n) >= 0 || !ref_encode(&c->point.x, x, &c->mod) ||
        !ref_encode(&c->point.z, z, &c->mod) ||
        !ref_encode(&c->translated.alpha, alpha, &c->mod) ||
        !ref_encode(&c->translated.beta, beta, &c->mod)) {
        c->status = REF_ECM_ERROR;
        return;
    }

    /* Discriminant factors beta and alpha²-4*beta must be checked
     * separately to recover a proper factor even when another guard is zero. */
    ref_residue delta, four_beta;
    ref_square(&delta, &c->translated.alpha, &c->mod);
    ref_add(&four_beta, &c->translated.beta, &c->translated.beta, &c->mod);
    ref_add(&four_beta, &four_beta, &four_beta, &c->mod);
    ref_sub(&delta, &delta, &four_beta, &c->mod);
    if (encoded_guard(c, &c->point.z) || encoded_guard(c, &c->point.x) ||
        encoded_guard(c, &c->translated.beta) || encoded_guard(c, &delta)) {
        return;
    }
    if (c->saturated) {
        complete(c, false, 0);
    } else {
        start_one(c);
    }
}
#endif

static void setup_source(ref_batch *c)
{
    mpz_ptr x = c->scratch[0], z = c->scratch[1], a24 = c->scratch[2];
    c->two_ready = c->saturated = false;
    mpz_set_ui(x, 0);
    mpz_set_ui(z, 0);
    mpz_set_ui(a24, 0);
    mpz_set_ui(c->factor, 0);

    size_t index = c->source_offset + c->progress.completed;
    ref_source_status status;
#ifdef REF_WITH_POLYNOMIAL
    mpz_ptr beta = c->scratch[3];
    if (c->translated_source) {
        mpz_set_ui(beta, 0);
        status = c->translated_source(c->source_data, index, x, z, a24, beta, c->factor);
    } else
#endif
    {
        status = c->source(c->source_data, index, x, z, a24, c->factor);
    }
    switch (status) {
        case REF_SOURCE_PENDING:
            break;
        case REF_SOURCE_CURVE:
#ifdef REF_WITH_POLYNOMIAL
            if (c->translated_source) {
                setup_translated(c, x, z, a24, beta);
                break;
            }
#endif
            if (ref_mapped_valid(c->n, x, z, a24) &&
                ref_mapped_encode(c, x, z, a24)) {
                setup_mapped(c);
            } else {
                c->status = REF_ECM_ERROR;
            }
            break;
        case REF_SOURCE_FACTOR:
            complete(c, true, 0);
            break;
        case REF_SOURCE_SATURATED:
            c->saturated = true;
            complete(c, false, 0);
            break;
        case REF_SOURCE_SKIP:
            complete(c, false, 0);
            break;
        case REF_SOURCE_CANCELLED:
            c->status = REF_ECM_CANCELLED;
            break;
        case REF_SOURCE_ALLOCATION:
            c->status = REF_ECM_ALLOCATION;
            break;
        default:
            c->status = REF_ECM_ERROR;
            break;
    }
}

/* Fixed-base families share the affine x-coordinate 2. An optional
 * batch exponent applies the full stage-one LCM with a ladder whose
 * differential point is that common base. */
static void fixed_base_point(ref_batch *c)
{
    c->point.z = c->mod.one;
    ref_add(&c->point.x, &c->mod.one, &c->mod.one, &c->mod);
}

static void start_fixed_base(ref_batch *c)
{
    fixed_base_point(c);
    start_one(c);
    if (c->plan->exponent) {
        ref_double(&c->previous, &c->point, &c->a24, &c->mod);
        c->position = mpz_sizeinbase(c->plan->exponent, 2) - 1;
        c->phase = REF_ONE_BATCH;
    }
}

static void setup_batch_square(ref_batch *c, uint64_t sigma)
{
    mp_limb_t numerator = (mp_limb_t)(sigma * sigma);
    mpz_ptr num = c->scratch[0], base = c->scratch[1], check = c->scratch[2];
    mpz_set_ui(num, numerator);
    mpz_set_ui(base, 0);
    mpz_setbit(base, GMP_NUMB_BITS);

    /* d = sigma^2 / 2^64, A = 4*d - 2, and x(P) = 2. Multiplying
     * by the odd modulus's unit 2^64 clears the denominator in checks
     * for d, d-1, and the twist coefficient 2*(1+8*d). */
    if (square_guard(c, num)) {
        return;
    }
    mpz_sub(check, num, base);
    if (square_guard(c, check)) {
        return;
    }
    mpz_mul_2exp(check, num, 3);
    mpz_add(check, check, base);
    if (square_guard(c, check)) {
        return;
    }
    if (c->saturated) {
        complete(c, false, 0);
        return;
    }

    c->a24.dyadic_numerator = numerator;
    ref_mul_dyadic(&c->a24.encoded, &c->mod.one, numerator, &c->mod);
    start_fixed_base(c);
}

static void setup_batch_2(ref_batch *c, uint64_t sigma)
{
    ref_residue *d = &c->a24.encoded;
    int result = ref_batch_2_coefficient(c, sigma, d);
    if (result == -2) {
        c->status = REF_ECM_ERROR;
        return;
    }
    if (result) {
        c->saturated = result < 0;
        complete(c, result > 0, 0);
        return;
    }

    /* d=0 or 1 is singular; 1+8*d is the twist factor at (2:1).
     * Check these separately to recover proper divisors of simultaneous zeros. */
    ref_residue delta, twist;
    ref_sub(&delta, d, &c->mod.one, &c->mod);
    ref_add(&twist, d, d, &c->mod);
    ref_add(&twist, &twist, &twist, &c->mod);
    ref_add(&twist, &twist, &twist, &c->mod);
    ref_add(&twist, &twist, &c->mod.one, &c->mod);
    if (encoded_guard(c, d) || encoded_guard(c, &delta) ||
        encoded_guard(c, &twist)) {
        return;
    }
    if (c->saturated) {
        complete(c, false, 0);
    } else {
        start_fixed_base(c);
    }
}

static void setup(ref_batch *c)
{
    mpz_ptr u = c->scratch[0], v = c->scratch[1], x = c->scratch[2];
    mpz_ptr z = c->scratch[3], t = c->scratch[4], inverse = c->scratch[5];
    unsigned long sigma = (unsigned long)c->sigmas[c->progress.completed];
    c->saturated = c->direct = c->two_ready = false;
    c->a24.dyadic_numerator = 0;
    if (c->plan->family == REF_BATCH_SQUARE) {
        setup_batch_square(c, sigma);
        return;
    }
    if (c->plan->family == REF_BATCH_2) {
        setup_batch_2(c, sigma);
        return;
    }

    /* Suyama's parametrization with projective x = (u^3 : v^3).
     * Inverting the denominator of a24 also checks u and v are units. */
    mpz_set_ui(u, sigma);
    mpz_mul(u, u, u);
    mpz_sub_ui(u, u, 5);
    mpz_mod(u, u, c->n);
    mpz_set_ui(v, sigma);
    mpz_mul_ui(v, v, 4);
    mpz_mod(v, v, c->n);
    mpz_powm_ui(x, u, 3, c->n);
    mpz_powm_ui(z, v, 3, c->n);

    mpz_mul(t, x, v);
    mpz_mul_ui(t, t, 16);
    mpz_mod(t, t, c->n);
    if (!mpz_invert(inverse, t, c->n)) {
        if (!setup_gcd(c, t)) {
            c->status = REF_ECM_ERROR;
        }
        return;
    }
    if (!ref_encode(&c->point.x, x, &c->mod) ||
        !ref_encode(&c->point.z, z, &c->mod)) {
        c->status = REF_ECM_ERROR;
        return;
    }

    mpz_sub(t, v, u);
    mpz_powm_ui(t, t, 3, c->n);
    mpz_mul_ui(u, u, 3);
    mpz_add(u, u, v);
    mpz_mul(t, t, u);
    mpz_mul(t, t, inverse);
    mpz_mod(t, t, c->n);
    if (!ref_encode(&c->a24.encoded, t, &c->mod)) {
        c->status = REF_ECM_ERROR;
        return;
    }

    /* A^2 - 4 = 16*a24*(a24 - 1) and N is odd. */
    mpz_sub_ui(u, t, 1);
    mpz_mul(u, u, t);
    if (!setup_gcd(c, u)) {
        start_one(c);
    }
}

/* Compare gcd with the two trivial divisors while keeping its exact value. */
static int divisor(ref_batch *c, const ref_residue *value)
{
    ref_gcd(c->factor, value, c->n, &c->mod);
    if (mpz_cmp_ui(c->factor, 1) == 0) {
        return 0;
    }
    return mpz_cmp(c->factor, c->n) == 0 ? -1 : 1;
}

static void advance_one(ref_batch *c)
{
    if (++c->position == c->plan->one_count ||
        c->position - c->group_start == REF_ONE_GROUP) {
        int result = divisor(c, &c->point.z);
        if (result > 0) {
            complete(c, true, 1);
        } else if (result < 0) {
            c->group_end = c->position;
            c->position = c->group_start;
            c->point = c->saved;
            c->recovery_power = 1;
            c->phase = REF_ONE_RECOVERY;
        } else {
            c->group_start = c->position;
        }
    }
}

static bool run_prac(ref_batch *c, uint32_t first, size_t count)
{
#ifdef REF_WITH_POLYNOMIAL
    if (c->translated_source) {
        return ref_translated_prac_packed(&c->point, &c->point, c->plan->chains,
                                            first, count, &c->translated, &c->mod);
    }
#endif
    return ref_prac_multiply_packed(&c->point, &c->point, c->plan->chains,
                                     first, count, &c->a24, &c->mod);
}

static void multiply_one(ref_batch *c, uint32_t scalar)
{
#ifdef REF_WITH_POLYNOMIAL
    if (c->translated_source) {
        ref_translated_multiply(&c->point, &c->point, scalar, &c->translated, &c->mod);
        return;
    }
#endif
    ref_multiply(&c->point, &c->point, scalar, &c->a24, &c->mod);
}

static void stage_one(ref_batch *c)
{
    if (c->position == c->plan->one_count) {
        c->two_ready = true;
        c->position = 0;
        c->phase = REF_TWO_SETUP;
        return;
    }

    if (c->position == c->group_start) {
        c->saved = c->point;
    }
    size_t count = 0;
    if (c->plan->chain_offsets) {
        uint32_t first = c->plan->chain_offsets[c->position];
        count = c->plan->chain_offsets[c->position + 1] - first;
        if (count && !run_prac(c, first, count)) {
            /* The failed program leaves the original point live. Charge
             * the ladder replay as a separate cancellable action. */
            c->phase = REF_ONE_LADDER_RETRY;
            return;
        }
    }
    if (!count) {
        uint32_t power = c->plan->one[c->position].power;
        multiply_one(c, power);
    }
    advance_one(c);
}

static void retry_one(ref_batch *c)
{
    uint32_t power = c->plan->one[c->position].power;
    multiply_one(c, power);
    c->phase = REF_ONE;
    advance_one(c);
}

static void stage_one_batch(ref_batch *c)
{
    mp_srcptr words = mpz_limbs_read(c->plan->exponent);
    for (unsigned i = 0; i < REF_LADDER_BITS && c->position; ++i) {
        size_t bit = --c->position;
        bool set = (words[bit / GMP_NUMB_BITS] >> (bit % GMP_NUMB_BITS)) & 1u;
        ref_batch_ladder_bit(&c->point, &c->previous, set, !bit, &c->a24,
                             &c->mod);
    }
    if (c->position) {
        return;
    }

    int result = divisor(c, &c->point.z);
    if (result > 0) {
        complete(c, true, 1);
    } else if (result < 0) {
        /* A whole-exponent GCD can hide distinct proper factors. Restore
         * the original point and use the existing ordered prime recovery. */
        fixed_base_point(c);
        start_one(c);
    } else {
        c->two_ready = true;
        c->phase = REF_TWO_SETUP;
    }
}

static void recover_one(ref_batch *c)
{
    const ref_prime_power *power = &c->plan->one[c->position];
    multiply_one(c, power->prime);

    int result = divisor(c, &c->point.z);
    if (result > 0) {
        complete(c, true, 1);
    } else if (result < 0) {
        int x_result = divisor(c, &c->point.x);
        c->saturated = x_result <= 0;
        complete(c, !c->saturated, 1);
    } else {
        c->recovery_power *= power->prime;
        if (c->recovery_power == power->power) {
            c->recovery_power = 1;
            if (++c->position == c->group_end) {
                c->group_start = c->position;
                c->phase = REF_ONE;
            }
        }
    }
}

static int normalize(ref_batch *c, ref_point *points, unsigned count)
{
    /* The caller bounds this by a giant block or half the admitted wheel. */
    ref_residue prefix[count];
    prefix[0] = points[0].z;
    for (unsigned i = 1; i < count; ++i) {
        ref_mul(&prefix[i], &prefix[i - 1], &points[i].z, &c->mod);
    }

    mpz_ptr inverse = c->scratch[0];
    ref_decode(inverse, &prefix[count - 1], &c->mod);
    if (!mpz_invert(inverse, inverse, c->n)) {
        if (divisor(c, &prefix[count - 1]) > 0) {
            return 1;
        }
        for (unsigned i = 0; i < count; ++i) {
            if (divisor(c, &points[i].z) > 0) {
                return 1;
            }
        }
        return -1;
    }

    /* One inverse of the product gives all reciprocal denominators.
     * Leave the raw Z slots live until the backwards pass consumes them. */
    ref_residue carry, reciprocal;
    if (!ref_encode(&carry, inverse, &c->mod)) {
        c->status = REF_ECM_ERROR;
        return -1;
    }
    for (unsigned i = count - 1; i > 0; --i) {
        ref_mul(&reciprocal, &carry, &prefix[i - 1], &c->mod);
        ref_mul(&points[i].x, &points[i].x, &reciprocal, &c->mod);
        ref_mul(&carry, &carry, &points[i].z, &c->mod);
    }
    ref_mul(&points[0].x, &points[0].x, &carry, &c->mod);
    return 0;
}

static void setup_two(ref_batch *c)
{
#ifdef REF_WITH_POLYNOMIAL
    if (c->plan->wheel) {
        c->phase = REF_TWO_POLYNOMIAL;
        c->status = ref_wide_begin(c);
        return;
    }
#endif
    if (!c->plan->two_count) {
        complete(c, false, 0);
        return;
    }
    c->term_count = 0;
    c->product = c->mod.one;
    c->center = c->giant_count = 0;
    c->phase = REF_TWO;
    unsigned half = c->plan->paired_wheel / 2;
    uint32_t last_prime =
        ref_continuation_prime(c->plan->two[c->plan->two_count - 1]);
    if (last_prime < half) {
        c->direct = true;
        return;
    }

    c->baby[1] = c->point;
    ref_double(&c->baby[2], &c->point, &c->a24, &c->mod);
    for (unsigned i = 3; i <= half; ++i) {
        ref_difference_add(&c->baby[i], &c->baby[i - 1], &c->point,
                            &c->baby[i - 2], &c->mod);
    }
    ref_double(&c->step, &c->baby[half], &c->a24, &c->mod);
    int result = normalize(c, c->baby + 1, half);
    if (result == 0) {
        result = divisor(c, &c->step.z);
    }
    if (result > 0) {
        complete(c, true, 2);
    } else {
        c->direct = result < 0;
    }
}

#ifdef REF_WITH_POLYNOMIAL
static void stage_two_polynomial(ref_batch *c)
{
    ref_status outcome = ref_wide_step(c);
    if (outcome == REF_ECM_FACTOR || outcome == REF_ECM_MISS) {
        complete(c, outcome == REF_ECM_FACTOR, 2);
    } else {
        c->status = outcome;
    }
}
#endif

static void next_giant(ref_batch *c)
{
    ref_point next;
    uint32_t wheel = c->plan->paired_wheel;
    if (c->center == wheel) {
        ref_double(&next, &c->step, &c->a24, &c->mod);
    } else {
        ref_difference_add(&next, &c->giant, &c->step,
                           &c->previous, &c->mod);
    }
    c->previous = c->giant;
    c->giant = next;
    c->center += wheel;
}

/* Brent-Suyama style baby-step/giant-step shares multiples of the
 * wheel between nearby primes. The X-coordinate is sign-invariant,
 * so reflected prime offsets can share a single test. */
static void prepare_giants(ref_batch *c, uint32_t first)
{
    uint32_t wheel = c->plan->paired_wheel;
    if (c->center && c->center + wheel == first) {
        next_giant(c);
    } else {
        uint32_t multiple = first / wheel;
        ref_multiply(&c->giant, &c->step, multiple,
                     &c->a24, &c->mod);
        ref_multiply(&c->previous, &c->step, multiple - 1,
                     &c->a24, &c->mod);
        c->center = first;
        if (multiple > 1) {
            int result = divisor(c, &c->previous.z);
            if (result > 0) {
                complete(c, true, 2);
                return;
            }
            if (result < 0) {
                c->direct = true;
                return;
            }
        }
    }

    uint32_t last_prime =
        ref_continuation_prime(c->plan->two[c->plan->two_count - 1]);
    uint32_t last = ref_wheel_center(last_prime, wheel);
    unsigned count = (last - first) / wheel + 1;
    if (count > REF_GIANT_BLOCK) {
        count = REF_GIANT_BLOCK;
    }
    c->giants[0] = c->giant;
    for (unsigned i = 1; i < count; ++i) {
        next_giant(c);
        c->giants[i] = c->giant;
    }

    int result = normalize(c, c->giants, count);
    if (result > 0) {
        complete(c, true, 2);
        return;
    }
    c->direct = result < 0;
    c->giant_first = first;
    c->giant_count = count;
}

static void direct_term(ref_batch *c, ref_residue *term, uint32_t prime)
{
    ref_point multiple;
    ref_multiply(&multiple, &c->point, prime, &c->a24, &c->mod);
    *term = multiple.z;
}

static void stage_two(ref_batch *c)
{
    if (c->position == c->plan->two_count || c->term_count == REF_GCD_BATCH) {
        if (c->term_count) {
            int result = divisor(c, &c->product);
            if (result > 0) {
                complete(c, true, 2);
                return;
            }
            if (result < 0) {
                c->recovery = c->position - c->term_count;
                c->phase = REF_TWO_RECOVERY;
                return;
            }
            c->product = c->mod.one;
            c->term_count = 0;
        }
        if (c->position == c->plan->two_count) {
            complete(c, false, 0);
        }
        return;
    }

    uint32_t record = c->plan->two[c->position];
    uint32_t prime = ref_continuation_prime(record);
    uint32_t wheel = c->plan->paired_wheel;
    uint32_t center = ref_wheel_center(prime, wheel);
    uint32_t offset = prime > center ? prime - center : center - prime;
    ref_residue *term = &c->terms[c->term_count];

    if (!c->direct && center && offset) {
        if (!c->giant_count || center > c->center) {
            prepare_giants(c, center);
            if (c->phase != REF_TWO || c->status != REF_ECM_MORE) {
                return;
            }
        }
        if (!c->direct) {
            /* Changing units in either projective scale cannot change the
             * gcd of a cross product or its product with the other terms. */
            const ref_point *g = &c->giants[(center - c->giant_first) / wheel];
            ref_sub(term, &g->x, &c->baby[offset].x, &c->mod);
        }
    }
    if (c->direct || !center || !offset) {
        direct_term(c, term, prime);
        uint32_t other = ref_partner(record, center);
        if (other) {
            ref_residue second;
            direct_term(c, &second, other);
            ref_mul(term, term, &second, &c->mod);
        }
    }

    ref_mul(&c->product, &c->product, term, &c->mod);
    ++c->term_count;
    ++c->position;
}

static void recover_two(ref_batch *c)
{
    size_t start = c->position - c->term_count;
    int result = divisor(c, &c->terms[c->recovery - start]);
    if (result < 0) {
        /* Check both admitted primes of a pair individually. Distinct
         * signs can expose different factors of a saturated term. */
        uint32_t record = c->plan->two[c->recovery];
        uint32_t prime = ref_continuation_prime(record);
        uint32_t other = ref_partner(
            record, ref_wheel_center(prime, c->plan->paired_wheel));
        ref_residue term;
        direct_term(c, &term, prime);
        result = divisor(c, &term);
        c->saturated |= result < 0;
        if (result <= 0 && other) {
            direct_term(c, &term, other);
            result = divisor(c, &term);
            c->saturated |= result < 0;
        }
    }

    if (result > 0) {
        complete(c, true, 2);
    } else if (++c->recovery == c->position) {
        c->product = c->mod.one;
        c->term_count = 0;
        c->phase = REF_TWO;
    }
}

void ref_curve_action(ref_batch *c)
{
    switch (c->phase) {
        case REF_SETUP: setup(c); break;
        case REF_SETUP_MAPPED: setup_mapped(c); break;
        case REF_SETUP_SOURCE: setup_source(c); break;
        case REF_ONE: stage_one(c); break;
        case REF_ONE_LADDER_RETRY: retry_one(c); break;
        case REF_ONE_RECOVERY: recover_one(c); break;
        case REF_ONE_BATCH: stage_one_batch(c); break;
        case REF_TWO_SETUP: setup_two(c); break;
        case REF_TWO_POLYNOMIAL:
#ifdef REF_WITH_POLYNOMIAL
            stage_two_polynomial(c);
#else
            c->status = REF_ECM_ERROR;
#endif
            break;
        case REF_TWO: stage_two(c); break;
        case REF_TWO_RECOVERY: recover_two(c); break;
    }
}
