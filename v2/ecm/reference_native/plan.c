#include "plan.h"

#include <stdlib.h>
#include <string.h>

#include "chain.h"

static uint32_t continuation_record(uint32_t prime, uint32_t b1, uint32_t b2,
                                    uint32_t wheel,
                                    const unsigned char *composite)
{
    uint32_t center = ref_wheel_center(prime, wheel);
    if (!center || prime == center) {
        return prime;
    }
    uint32_t other = 2 * center - prime;
    if (other > b1 && other <= b2 && !composite[other / 2]) {
        /* Both candidates are odd and in the same wheel cell. Its checked
         * x-coordinate equality covers both signs of the offset. */
        return prime > other ? 0 : prime | REF_PAIR_BIT;
    }

    return prime;
}

/* Sieve prime powers once for the stage-one LCM. Store only the
 * stage-two prime tests after deduplicating valid wheel reflections. */
ref_plan *ref_plan_create_paired(uint32_t b1, uint32_t b2, uint32_t wheel)
{
    if (b1 < 2 || b2 < b1 || b2 > REF_MAX_B2 ||
        (wheel != REF_WHEEL && wheel != 630 && wheel != 2310)) {
        return NULL;
    }

    /* Count before allocating the durable plan. Only odd integers occupy
     * slots in the temporary sieve and the final plan contains primes only. */
    unsigned char *composite = calloc(b2 / 2 + 1, 1);
    ref_plan *plan = calloc(1, sizeof(*plan));
    if (!composite || !plan) {
        free(composite);
        free(plan);
        return NULL;
    }

    for (uint32_t p = 3; p <= b2 / p; p += 2) {
        if (!composite[p / 2]) {
            for (uint32_t multiple = p * p; multiple <= b2; multiple += 2 * p) {
                composite[multiple / 2] = 1;
            }
        }
    }

    plan->paired_wheel = wheel;
    plan->one_count = 1;
    for (uint32_t p = 3; p <= b2; p += 2) {
        if (!composite[p / 2]) {
            if (p <= b1) {
                ++plan->one_count;
            } else if (continuation_record(p, b1, b2, wheel, composite)) {
                ++plan->two_count;
            }
        }
    }
    plan->one = malloc(plan->one_count * sizeof(*plan->one));
    if (plan->two_count) {
        plan->two = malloc(plan->two_count * sizeof(*plan->two));
    }
    if (!plan->one || (plan->two_count && !plan->two)) {
        free(composite);
        ref_plan_destroy(plan);
        return NULL;
    }

    size_t first = 0, second = 0;
    for (uint32_t p = 2; p <= b2; p += 1 + (p & 1)) {
        if (p == 2 || !composite[p / 2]) {
            if (p <= b1) {
                uint32_t power = p;
                while (power <= b1 / p) {
                    power *= p;
                }
                plan->one[first++] = (ref_prime_power){p, power};
            } else {
                uint32_t record = continuation_record(p, b1, b2, wheel, composite);
                if (record) {
                    plan->two[second++] = record;
                }
            }
        }
    }
    free(composite);
    return plan;
}

ref_plan *ref_plan_create(uint32_t b1, uint32_t b2)
{
    return ref_plan_create_paired(b1, b2, REF_WHEEL);
}

static ref_plan *extended_plan(uint32_t b1, uint32_t b2, uint32_t wheel,
                               uint32_t block, unsigned codec, unsigned prac,
                               bool square13)
{
    if (!wheel || wheel % REF_WHEEL || prac > 1 ||
        (square13 && wheel % 13 == 0)) {
        return NULL;
    }
    ref_plan *plan = prac ?
        ref_plan_create_prac(b1, b2, REF_WHEEL, wheel, block, codec) :
        ref_plan_create_wide_codec(b1, b2, wheel, block, codec);
    if (plan) {
        plan->dickson3 = !square13;
        plan->square13 = square13;
    }
    return plan;
}

ref_plan *ref_plan_create_dickson3(uint32_t b1, uint32_t b2, uint32_t wheel,
                                  uint32_t block, unsigned codec, unsigned prac)
{
    return extended_plan(b1, b2, wheel, block, codec, prac, false);
}

ref_plan *ref_plan_create_square13(uint32_t b1, uint32_t b2, uint32_t wheel,
                                  uint32_t block, unsigned codec, unsigned prac)
{
    return extended_plan(b1, b2, wheel, block, codec, prac, true);
}

void ref_plan_destroy(ref_plan *plan)
{
    if (plan) {
        if (plan->exponent) {
            mpz_clear(plan->exponent);
            free(plan->exponent);
        }
        free(plan->one);
        free(plan->two);
        free(plan->chain_offsets);
        free(plan->chains);
        free(plan->wide_options);
        free(plan);
    }
}

unsigned ref_wide_supported(void)
{
#ifdef REF_WITH_POLYNOMIAL
    return 1;
#else
    return 0;
#endif
}

int ref_wide_geometry(uint32_t b1, uint32_t b2, uint32_t wheel, uint32_t block)
{
    if (!ref_wide_supported() || b1 > REF_WIDE_MAX_B1 || b2 <= b1 ||
        b2 > REF_WIDE_MAX_B2 || wheel < 6 || wheel > b1 || wheel > 100000 ||
        (wheel & 1) || !block || block > 8192) {
        return -1;
    }

    /* Half the reduced residues are positive baby offsets. Count them
     * before any curve can reach the polynomial owner. */
    uint32_t phi = wheel, remaining = wheel;
    for (uint32_t p = 2; p <= remaining / p; ++p) {
        if (remaining % p == 0) {
            phi -= phi / p;
            do {
                remaining /= p;
            } while (remaining % p == 0);
        }
    }
    if (remaining > 1) {
        phi -= phi / remaining;
    }
    return phi / 2 <= 8192 && block <= phi / 2 ? 0 : -1;
}

#ifndef REF_WITH_POLYNOMIAL
unsigned ref_wide_codecs(void)
{
    return 0;
}
#endif

ref_plan *ref_plan_create_wide_codec(uint32_t b1, uint32_t b2,
                                    uint32_t wheel, uint32_t block,
                                    unsigned codec)
{
    if (ref_wide_geometry(b1, b2, wheel, block) || codec > REF_WIDE_RNS_SHORT_ROOT_PROJECTION ||
        !(ref_wide_codecs() & (1u << codec))) {
        return NULL;
    }

    ref_plan *plan = ref_plan_create(b1, b1);
    if (plan) {
        plan->b1 = b1;
        plan->wide_b2 = b2;
        plan->wheel = wheel;
        plan->block = block;
        plan->codec = codec;
    }
    return plan;
}

ref_plan *ref_plan_create_wide(uint32_t b1, uint32_t b2,
                              uint32_t wheel, uint32_t block)
{
    return ref_plan_create_wide_codec(b1, b2, wheel, block, 0);
}

static ref_plan *fixed_base_plan(uint32_t b1, uint32_t b2, uint32_t wheel,
                                 uint32_t block, unsigned codec,
                                 ref_curve_family family)
{
    if (!wheel && (block || codec)) {
        return NULL;
    }
    ref_plan *plan = wheel ? ref_plan_create_wide_codec(b1, b2, wheel, block, codec)
                           : ref_plan_create(b1, b2);
    if (plan) {
        plan->family = family;
    }
    return plan;
}

ref_plan *ref_plan_create_batch_square(uint32_t b1, uint32_t b2,
                                      uint32_t wheel, uint32_t block,
                                      unsigned codec)
{
    return fixed_base_plan(b1, b2, wheel, block, codec, REF_BATCH_SQUARE);
}

static void prime_power_product(mpz_ptr out, const ref_prime_power *powers,
                                size_t count)
{
    if (count <= 32) {
        mpz_set_ui(out, 1);
        for (size_t i = 0; i < count; ++i) {
            mpz_mul_ui(out, out, powers[i].power);
        }
        return;
    }

    /* Balanced products bound temporary storage and avoid repeatedly
     * multiplying a full-size LCM by individual prime powers. */
    size_t half = count / 2;
    mpz_t upper;
    mpz_init(upper);
    prime_power_product(out, powers, half);
    prime_power_product(upper, powers + half, count - half);
    mpz_mul(out, out, upper);
    mpz_clear(upper);
}

static ref_plan *with_exponent(ref_plan *plan)
{
    if (!plan) {
        return NULL;
    }
    plan->exponent = malloc(sizeof(*plan->exponent));
    if (!plan->exponent) {
        ref_plan_destroy(plan);
        return NULL;
    }
    mpz_init(plan->exponent);
    prime_power_product(plan->exponent, plan->one, plan->one_count);
    return plan;
}

ref_plan *ref_plan_create_batch_ladder(uint32_t b1, uint32_t b2,
                                      uint32_t wheel, uint32_t block,
                                      unsigned codec)
{
    return with_exponent(ref_plan_create_batch_square(b1, b2, wheel, block, codec));
}

ref_plan *ref_plan_create_batch_2(uint32_t b1, uint32_t b2,
                                 uint32_t wheel, uint32_t block,
                                 unsigned codec, unsigned ladder)
{
    if (ladder > 1) {
        return NULL;
    }
    ref_plan *plan = fixed_base_plan(b1, b2, wheel, block, codec, REF_BATCH_2);
    return ladder ? with_exponent(plan) : plan;
}

ref_plan *ref_plan_create_prac(uint32_t b1, uint32_t b2, uint32_t paired_wheel,
                               uint32_t polynomial_wheel, uint32_t block,
                               unsigned codec)
{
    if (polynomial_wheel ? paired_wheel != REF_WHEEL : (block || codec)) {
        return NULL;
    }
    ref_plan *plan = polynomial_wheel ?
        ref_plan_create_wide_codec(b1, b2, polynomial_wheel, block, codec) :
        ref_plan_create_paired(b1, b2, paired_wheel);
    if (!plan) {
        return NULL;
    }

    _Static_assert(REF_PRAC_DIFF_DOUBLE_B < 8 && REF_PRAC_REVERSE == 128u,
                   "packed PRAC requires three-bit rules and the original reversal bit");
    /* Offsets refer to opcodes. Store the rule in three bits and the
     * reversal in the fourth, with two opcodes per allocated byte. */
    size_t capacity = plan->one_count * 12, used = 0;
    size_t maximum = plan->one_count * REF_PRAC_MAX;
    plan->chains = malloc((capacity + 1) / 2);
    plan->chain_offsets = malloc((plan->one_count + 1) * sizeof(uint32_t));
    if (!plan->chains || !plan->chain_offsets) {
        ref_plan_destroy(plan);
        return NULL;
    }
    for (size_t i = 0; i < plan->one_count; ++i) {
        unsigned char program[REF_PRAC_MAX];
        ref_prime_power entry = plan->one[i];
        unsigned count = ref_prac_compile(entry.power, entry.prime, program);
        if (used + count > capacity) {
            capacity = capacity * 2 < maximum ? capacity * 2 : maximum;
            if (capacity < used + count) {
                capacity = used + count;
            }
            unsigned char *chains = realloc(plan->chains, (capacity + 1) / 2);
            if (!chains) {
                ref_plan_destroy(plan);
                return NULL;
            }
            plan->chains = chains;
        }
        plan->chain_offsets[i] = (uint32_t)used;
        for (unsigned j = 0; j < count; ++j, ++used) {
            unsigned opcode = (program[j] & ~REF_PRAC_REVERSE) |
                              ((program[j] & REF_PRAC_REVERSE) >> 4);
            if (used & 1) {
                plan->chains[used / 2] |= (unsigned char)(opcode << 4);
            } else {
                plan->chains[used / 2] = (unsigned char)opcode;
            }
        }
    }
    plan->chain_offsets[plan->one_count] = (uint32_t)used;
    return plan;
}
