/* Keep the ordinary prime powers, PRAC compiler and other geometries. */
#define ref_plan_create_prac ref_standard_plan_create_prac
#include "plan.c"
#undef ref_plan_create_prac

#include "repacked630.h"
#include "repacked630_strict600_table.h"

_Static_assert(REF_MAX_B2 < REF_REPACKED_LAYOUT, "prime records overlap the layout bit");

ref_plan *ref_plan_create_prac(uint32_t b1, uint32_t b2, uint32_t paired_wheel,
                              uint32_t polynomial_wheel, uint32_t block, unsigned codec)
{
    if (b1 != 10000 || b2 != 600000 || paired_wheel != REF_REPACKED_WHEEL ||
        polynomial_wheel || block || codec) {
        return ref_standard_plan_create_prac(b1, b2, paired_wheel,
                                            polynomial_wheel, block, codec);
    }

    ref_plan *plan = ref_standard_plan_create_prac(b1, b1, paired_wheel, 0, 0, 0);
    if (!plan) {
        return NULL;
    }

    /* Use the native record format directly. The copy gives the plan
     * ordinary ownership, including destruction after a partial setup. */
    plan->two = malloc(sizeof(ref_repacked_strict600));
    if (!plan->two) {
        ref_plan_destroy(plan);
        return NULL;
    }
    memcpy(plan->two, ref_repacked_strict600, sizeof(ref_repacked_strict600));
    plan->two_count = sizeof(ref_repacked_strict600) / sizeof(*plan->two);
    plan->two[0] |= REF_REPACKED_LAYOUT;
    return plan;
}
