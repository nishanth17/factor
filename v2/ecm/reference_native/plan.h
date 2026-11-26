#ifndef FACTOR_REFERENCE_ECM_PLAN_H
#define FACTOR_REFERENCE_ECM_PLAN_H

#include "ecm.h"

#define REF_MAX_B2 10000000u
#define REF_MAX_CURVES 4096u

typedef struct {
    uint32_t prime, power;
} ref_prime_power;

struct ref_plan {
    ref_prime_power *one;
    uint32_t *two;
    size_t one_count, two_count;
};

#endif
