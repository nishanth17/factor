/* Use the ordinary powers and PRAC compiler. The explicit image
 * installs prepared descriptors only for the two checked continuations. */
#define ref_plan_create_prac ref_standard_plan_create_prac
#include "plan.c"
#undef ref_plan_create_prac

#include "repacked630.h"

#define REF_REPACKED_TERM_STREAMS
#include "repacked630_table.h"

_Static_assert(REF_MAX_B2 < REF_REPACKED_LAYOUT, "prime records overlap the layout bit");
_Static_assert(sizeof(ref_repacked_offsets) / sizeof(*ref_repacked_offsets) ==
               REF_REPACKED_BABIES + 1, "wrong number of baby offsets");

static bool expand_terms(uint32_t *output, size_t expected,
                         const uint8_t *input, size_t length)
{
    size_t position = 0, count = 0;
    uint32_t center = 0, slot = 0;
    while (position < length) {
        unsigned code = input[position++];
        if (!code) {
            if (position == length || !input[position] ||
                center + input[position] > UINT16_MAX) {
                return false;
            }
            center += input[position++];
            slot = 0;
            continue;
        }

        unsigned signs = code & 3u;
        unsigned delta = code >> 2;
        if (!signs || !center || count == expected || (!delta && position == length)) {
            return false;
        }
        unsigned next = delta ? slot + delta : input[position++];
        if (next <= slot || next > REF_REPACKED_BABIES) {
            return false;
        }
        slot = next;
        output[count++] = (signs << 30) | (center << 12) | ref_repacked_offsets[slot];
    }
    return count == expected;
}

ref_plan *ref_plan_create_prac(uint32_t b1, uint32_t b2, uint32_t paired_wheel,
                              uint32_t polynomial_wheel, uint32_t block, unsigned codec)
{
    if (b1 != 10000 || paired_wheel != REF_REPACKED_WHEEL || polynomial_wheel ||
        block || codec || (b2 != 554000 && b2 != 618000)) {
        return ref_standard_plan_create_prac(b1, b2, paired_wheel,
                                            polynomial_wheel, block, codec);
    }

    ref_plan *plan = ref_standard_plan_create_prac(b1, b1, paired_wheel, 0, 0, 0);
    if (!plan) {
        return NULL;
    }

    bool extended = b2 == 618000;
    const uint8_t *stream = extended ? ref_repacked_618000 : ref_repacked_554000;
    size_t length = extended ? sizeof(ref_repacked_618000) : sizeof(ref_repacked_554000);
    plan->two_count = extended ? REF_REPACKED_618000_COUNT : REF_REPACKED_554000_COUNT;
    plan->two = malloc(plan->two_count * sizeof(*plan->two));
    if (!plan->two || !expand_terms(plan->two, plan->two_count, stream, length)) {
        ref_plan_destroy(plan);
        return NULL;
    }
    plan->two[0] |= REF_REPACKED_LAYOUT;
    return plan;
}
