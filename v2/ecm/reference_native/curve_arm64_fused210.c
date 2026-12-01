/* Keep the packed continuation and its existing wheel-630 dispatch. */
#undef ref_curve_action
#include "curve_arm64_packed4.c"

void ref_fused210_curve_action(ref_batch *c)
{
    switch (c->phase) {
    case REF_TWO_SETUP:
        /* Stage one's recovery limit is dead here. Recompute the term
         * layout for every curve, including when a team binds a quotient. */
        c->group_end = c->plan->paired_wheel == REF_WHEEL &&
            c->mod.size == PAIRED_TERM_LIMBS && c->mod.prac_headroom;
        setup_two(c);
        return;
    case REF_TWO:
        if (c->group_end && c->term_count < REF_GCD_BATCH) {
            stage_two_packed(c);
            return;
        }
        /* At the 128-term boundary the ordinary action only checks the
         * accumulator. It does not read the densely packed recovery terms. */
        break;
    case REF_TWO_RECOVERY:
        if (c->group_end) {
            recover_two_packed(c);
            return;
        }
        break;
    default:
        break;
    }
    ref_curve_action(c);
}
