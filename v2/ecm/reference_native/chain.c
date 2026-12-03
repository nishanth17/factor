#include "chain.h"

#include <string.h>

static uint32_t gcd32(uint32_t a, uint32_t b)
{
    while (b) {
        uint32_t rest = a % b;
        a = b;
        b = rest;
    }
    return a;
}

static unsigned compile(uint32_t scalar, uint32_t split,
                         unsigned char out[REF_PRAC_MAX], unsigned limit)
{
    uint64_t d = scalar - split, e = 2 * (uint64_t)split - scalar;
    unsigned count = 0, cost = 11;  /* Opening doubling and closing addition. */
    while (d != e) {
        if (count == REF_PRAC_MAX || cost >= limit) {
            return 0;
        }

        uint64_t previous_sum = d + e;
        unsigned char code = 0;
        if (d < e) {
            uint64_t temporary = e;
            e = d;
            d = temporary;
            code = REF_PRAC_REVERSE;
        }

        /* Montgomery's reductions as used by the project's verified PRAC
         * builder. The code selects a fixed update of x(A), x(B), x(A-B).
         * Each step keeps the target d*A + e*B and decreases d+e. */
        ref_prac_rule rule;
        bool near = 4 * d <= 5 * e;
        if (near && (d + e) % 3 == 0) {
            uint64_t next_d = (2 * d - e) / 3;
            e = (2 * e - d) / 3;
            d = next_d;
            rule = REF_PRAC_THIRDS;
            cost += 18;
        } else if (near && (d - e) % 6 == 0) {
            d = (d - e) / 2;
            rule = REF_PRAC_ADD_DOUBLE_A;
            cost += 11;
        } else if (d <= 4 * e) {
            d -= e;
            rule = REF_PRAC_ADD;
            cost += 6;
        } else if ((d + e) % 2 == 0) {
            d = (d - e) / 2;
            rule = REF_PRAC_ADD_DOUBLE_A;
            cost += 11;
        } else if (d % 2 == 0) {
            d /= 2;
            rule = REF_PRAC_DIFF_DOUBLE_A;
            cost += 11;
        } else if (d % 3 == 0) {
            d = d / 3 - e;
            rule = REF_PRAC_TRIPLE_A_DIFF;
            cost += 23;
        } else if ((d + e) % 3 == 0) {
            d = (d - 2 * e) / 3;
            rule = REF_PRAC_TRIPLE_A_SUM;
            cost += 23;
        } else if ((d - e) % 3 == 0) {
            d = (d - e) / 3;
            rule = REF_PRAC_TRIPLE_A_SWAP;
            cost += 23;
        } else {
            e /= 2;
            rule = REF_PRAC_DIFF_DOUBLE_B;
            cost += 11;
        }
        if (!d || !e || d + e >= previous_sum) {
            return 0;
        }
        out[count++] = code | rule;
    }

    /* Encode the cost separately for the caller's bounded split selection. */
    return d == 1 && cost < limit ? (cost << 8) | count : 0;
}

/* Montgomery PRAC tries several two-scalar splits and bounds the
 * winning reduction chain against a binary ladder estimate. The
 * plan contains only exact integer instructions. */
unsigned ref_prac_compile(uint32_t scalar, uint32_t prime,
                          unsigned char output[REF_PRAC_MAX])
{
    if (scalar < 5 || !(scalar & 1)) {
        return 0;
    }

    /* Three exact rational approximations from the existing PRAC planner. */
    const uint32_t ratios[] = {618033989, 723606798, 580178728};
    unsigned best_cost = 11 * (31u - (unsigned)__builtin_clz(scalar));
    unsigned size = 0;
    for (unsigned i = 0; i < sizeof(ratios) / sizeof(*ratios); ++i) {
        uint32_t split = (uint32_t)((scalar * (uint64_t)ratios[i] +
                                     UINT64_C(500000000)) / UINT64_C(1000000000));
        if (split <= scalar / 2 || split >= scalar) {
            continue;
        }
        /* The plan stores a power of its known prime. Excluding one
         * residue class is sufficient to check coprimality. */
        bool coprime = prime ? split % prime != 0 : gcd32(scalar, split) == 1;
        if (!coprime) {
            continue;
        }
        unsigned char trial[REF_PRAC_MAX];
        unsigned result = compile(scalar, split, trial, best_cost);
        if (result) {
            best_cost = result >> 8;
            size = result & 255u;
            memcpy(output, trial, size);
        }
    }
    return size;
}
