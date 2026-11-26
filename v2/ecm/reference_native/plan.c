#include "plan.h"

#include <stdlib.h>

ref_plan *ref_plan_create(uint32_t b1, uint32_t b2)
{
    if (b1 < 2 || b2 < b1 || b2 > REF_MAX_B2) {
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

    plan->one_count = 1;
    for (uint32_t p = 3; p <= b2; p += 2) {
        if (!composite[p / 2]) {
            if (p <= b1) {
                ++plan->one_count;
            } else {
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
                plan->two[second++] = p;
            }
        }
    }
    free(composite);
    return plan;
}

void ref_plan_destroy(ref_plan *plan)
{
    if (plan) {
        free(plan->one);
        free(plan->two);
        free(plan);
    }
}
