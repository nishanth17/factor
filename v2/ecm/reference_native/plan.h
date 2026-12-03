#ifndef FACTOR_REFERENCE_ECM_PLAN_H
#define FACTOR_REFERENCE_ECM_PLAN_H

#include <stdbool.h>

#include "ecm.h"

#define REF_MAX_B2 10000000u
#define REF_MAX_CURVES 4096u
#define REF_WHEEL 210u
#define REF_PAIR_BIT UINT32_C(0x80000000)
#define REF_WIDE_MAX_B1 2000000u
#define REF_WIDE_MAX_B2 1000000000u
#define REF_WIDE_INTEGER_BYTES 64u

enum {
    REF_WIDE_DIRECT = 3, REF_WIDE_RNS,
    REF_WIDE_ROOTS_C, REF_WIDE_ROOTS_NEON, REF_WIDE_CODEC_ROOTS_NEON, REF_WIDE_RNS_RADIX4,
    REF_WIDE_RNS_MONTGOMERY_CRT, REF_WIDE_RNS_SHORT_MONTGOMERY_CRT,
    REF_WIDE_RNS_LATE_SHORT_MONTGOMERY_CRT, REF_WIDE_RNS_SHORT_ROOT_PROJECTION,
};

static inline bool ref_wide_uses_rns(unsigned codec)
{
    return codec == REF_WIDE_RNS || codec == REF_WIDE_RNS_RADIX4 ||
        codec == REF_WIDE_RNS_MONTGOMERY_CRT || codec == REF_WIDE_RNS_SHORT_MONTGOMERY_CRT ||
        codec == REF_WIDE_RNS_LATE_SHORT_MONTGOMERY_CRT || codec == REF_WIDE_RNS_SHORT_ROOT_PROJECTION;
}

typedef struct {
    uint32_t prime, power;
} ref_prime_power;

typedef enum {
    REF_SUYAMA, REF_BATCH_SQUARE, REF_BATCH_2,
} ref_curve_family;

/* The prime-power schedule, PRAC program and continuation geometry
 * are modulus-independent and can be shared by every worker lane. */
struct ref_plan {
    ref_prime_power *one;
    unsigned char *chains;
    uint32_t *chain_offsets;  /* Logical opcode offsets. */
    mpz_ptr exponent;
    uint32_t *two;  /* Prime plus REF_PAIR_BIT if its reflection is covered. */
    size_t one_count, two_count;
    uint32_t paired_wheel, b1, wide_b2, wheel, block;
    unsigned codec;
    struct polynomial_options *wide_options;
    bool dickson3;
    ref_curve_family family;
    bool square13;
};

static inline bool ref_sigma_valid(const ref_plan *plan, uint64_t sigma)
{
    return sigma >= 6 && (plan->family != REF_BATCH_SQUARE || sigma <= UINT32_MAX);
}

static inline uint32_t ref_wheel_center(uint32_t prime, uint32_t wheel)
{
    return (prime + wheel / 2) / wheel * wheel;
}

static inline uint32_t ref_continuation_prime(uint32_t record)
{
    return record & ~REF_PAIR_BIT;
}

static inline uint32_t ref_partner(uint32_t record, uint32_t center)
{
    return record & REF_PAIR_BIT ? 2 * center - ref_continuation_prime(record) : 0;
}

#endif
