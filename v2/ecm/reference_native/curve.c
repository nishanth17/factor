#include "curve.h"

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
        c->phase = REF_SETUP;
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

static void setup(ref_batch *c)
{
    mpz_ptr u = c->scratch[0], v = c->scratch[1], x = c->scratch[2];
    mpz_ptr z = c->scratch[3], t = c->scratch[4], inverse = c->scratch[5];
    unsigned long sigma = (unsigned long)c->sigmas[c->progress.completed];
    c->saturated = c->direct = c->two_ready = false;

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
    if (!ref_encode(&c->a24, t, &c->mod)) {
        c->status = REF_ECM_ERROR;
        return;
    }

    /* A^2 - 4 = 16*a24*(a24 - 1) and N is odd. */
    mpz_sub_ui(u, t, 1);
    mpz_mul(u, u, t);
    if (!setup_gcd(c, u)) {
        c->position = c->group_start = 0;
        c->phase = REF_ONE;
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
    uint32_t power = c->plan->one[c->position++].power;
    ref_multiply(&c->point, &c->point, power, &c->a24, &c->mod);
    if (c->position == c->plan->one_count ||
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

static void recover_one(ref_batch *c)
{
    const ref_prime_power *power = &c->plan->one[c->position];
    ref_multiply(&c->point, &c->point, power->prime, &c->a24, &c->mod);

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

static void setup_two(ref_batch *c)
{
    if (!c->plan->two_count) {
        complete(c, false, 0);
        return;
    }
    c->term_count = 0;
    c->product = c->mod.one;
    c->center = 0;
    c->phase = REF_TWO;
    if (c->plan->two[c->plan->two_count - 1] < REF_WHEEL / 2) {
        c->direct = true;
        return;
    }

    /* Keep both coordinates. A nonunit in the recurrence is a factoring
     * opportunity. If all factors see infinity, switch to direct multiples
     * instead of starting a recurrence from unusable projective state. */
    c->baby[1] = c->point;
    ref_double(&c->baby[2], &c->point, &c->a24, &c->mod);
    ref_residue guard = c->baby[2].z;
    for (unsigned i = 3; i <= REF_WHEEL / 2; ++i) {
        ref_difference_add(&c->baby[i], &c->baby[i - 1], &c->point,
                            &c->baby[i - 2], &c->mod);
        ref_mul(&guard, &guard, &c->baby[i].z, &c->mod);
    }

    int result = divisor(c, &guard);
    if (result < 0) {
        for (unsigned i = 2; i <= REF_WHEEL / 2; ++i) {
            if (divisor(c, &c->baby[i].z) > 0) {
                complete(c, true, 2);
                return;
            }
        }
    }
    if (result > 0) {
        complete(c, true, 2);
        return;
    }

    ref_double(&c->step, &c->baby[REF_WHEEL / 2], &c->a24, &c->mod);
    if (result == 0) {
        result = divisor(c, &c->step.z);
    }
    if (result > 0) {
        complete(c, true, 2);
        return;
    }
    c->direct = result < 0;
}

static bool advance_giant(ref_batch *c, uint32_t center)
{
    ref_point next;
    bool reseed = c->center == 0;
    if (reseed) {
        ref_multiply(&c->giant, &c->step, center / REF_WHEEL,
                     &c->a24, &c->mod);
        ref_multiply(&c->previous, &c->step, center / REF_WHEEL - 1,
                     &c->a24, &c->mod);
        c->center = center;
    } else {
        /* There may be empty wheel cells. Advance only one at an action
         * boundary so sparse intervals retain bounded observation latency. */
        if (c->center == REF_WHEEL) {
            ref_double(&next, &c->step, &c->a24, &c->mod);
        } else {
            ref_difference_add(&next, &c->giant, &c->step,
                               &c->previous, &c->mod);
        }
        c->previous = c->giant;
        c->giant = next;
        c->center += REF_WHEEL;
    }

    int result = divisor(c, &c->giant.z);
    if (result == 0 && reseed && c->center > REF_WHEEL) {
        result = divisor(c, &c->previous.z);
    }
    if (result > 0) {
        complete(c, true, 2);
        return false;
    }

    c->direct = result < 0;
    return c->direct || c->center == center;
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

    uint32_t prime = c->plan->two[c->position];
    uint32_t center = (prime + REF_WHEEL / 2) / REF_WHEEL * REF_WHEEL;
    uint32_t offset = prime > center ? prime - center : center - prime;
    ref_residue *term = &c->terms[c->term_count];
    if (!c->direct && center && offset && c->center != center) {
        if (!advance_giant(c, center)) {
            return;
        }
    }

    if (c->direct || !center || !offset) {
        direct_term(c, term, prime);
    } else {
        ref_residue cross;
        const ref_point *baby = &c->baby[offset];
        ref_mul(term, &c->giant.x, &baby->z, &c->mod);
        ref_mul(&cross, &c->giant.z, &baby->x, &c->mod);
        ref_sub(term, term, &cross, &c->mod);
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
        /* A cross product tests both signs. Direct replay checks just the
         * admitted prime and can split an otherwise saturated term. */
        ref_residue term;
        direct_term(c, &term, c->plan->two[c->recovery]);
        result = divisor(c, &term);
        c->saturated |= result < 0;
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
        case REF_ONE: stage_one(c); break;
        case REF_ONE_RECOVERY: recover_one(c); break;
        case REF_TWO_SETUP: setup_two(c); break;
        case REF_TWO: stage_two(c); break;
        case REF_TWO_RECOVERY: recover_two(c); break;
    }
}
