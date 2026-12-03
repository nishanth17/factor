/* Reuse the packed and ordinary implementations from the checked image. */
#undef ref_curve_action
#include "curve_arm64_packed4.c"

void ref_short4_curve_action(ref_batch *c)
{
    switch (c->phase) {
    case REF_TWO_SETUP:
        /* Stage one's recovery end is dead once stage two begins. Keep
         * the chosen term layout in that slot until this curve settles.
         * A padded three-word modulus keeps its 128-term GCD cadence. */
        c->group_end = c->plan->paired_wheel == 630 &&
            c->mod.size == PAIRED_TERM_LIMBS && c->mod.prac_headroom &&
            c->mod.n.limb[3] != 0;
        setup_two(c);
        break;
    case REF_TWO:
        if (c->group_end) {
            stage_two_packed(c);
        } else {
            stage_two(c);
        }
        break;
    case REF_TWO_RECOVERY:
        if (c->group_end) {
            recover_two_packed(c);
        } else {
            recover_two(c);
        }
        break;
    default:
        ref_curve_action_standard(c);
        break;
    }
}
