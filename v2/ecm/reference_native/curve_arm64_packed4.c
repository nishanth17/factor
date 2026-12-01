#include "curve.h"

/* Build the shared curve phases in this translation unit. Keeping the
 * original unit unchanged preserves the other images and their checkpoints. */
static void ref_curve_action_standard(ref_batch *c);
#define ref_curve_action ref_curve_action_standard
#include "curve.c"
#undef ref_curve_action

#define PAIRED_TERM_LIMBS 4u
#define TERMS_PER_SLOT (ECM_REF_MAX_LIMBS / PAIRED_TERM_LIMBS)
#define PACKED_GCD_BATCH (REF_GCD_BATCH * TERMS_PER_SLOT)

void ref_paired_term4_arm64(mp_limb_t *product, mp_limb_t *term,
    const mp_limb_t *left, const mp_limb_t *right, const mp_limb_t *n,
    mp_limb_t negative_inverse);

/* A four-limb term fits wholly within its owning residue's limb array.
 * The standard term buffer holds four times as many recovery terms. */
static mp_limb_t *packed_term(ref_batch *c, size_t index)
{
    return c->terms[index / TERMS_PER_SLOT].limb
        + (index % TERMS_PER_SLOT) * PAIRED_TERM_LIMBS;
}

static void stage_two_packed(ref_batch *c)
{
    if (c->position == c->plan->two_count ||
        c->term_count == PACKED_GCD_BATCH) {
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

    uint32_t record = c->plan->two[c->position];
    uint32_t prime = ref_continuation_prime(record);
    uint32_t wheel = c->plan->paired_wheel;
    uint32_t center = ref_wheel_center(prime, wheel);
    uint32_t offset = prime > center ? prime - center : center - prime;

    if (!c->direct && center && offset) {
        if (!c->giant_count || center > c->center) {
            prepare_giants(c, center);
            if (c->phase != REF_TWO || c->status != REF_ECM_MORE) {
                return;
            }
        }
        if (!c->direct) {
            const ref_point *g = &c->giants[(center - c->giant_first) / wheel];
            ref_paired_term4_arm64(c->product.limb, packed_term(c, c->term_count),
                g->x.limb, c->baby[offset].x.limb, c->mod.n.limb,
                c->mod.negative_inverse);
            ++c->term_count;
            ++c->position;
            return;
        }
    }

    ref_residue term;
    direct_term(c, &term, prime);
    uint32_t other = ref_partner(record, center);
    if (other) {
        ref_residue second;
        direct_term(c, &second, other);
        ref_mul(&term, &term, &second, &c->mod);
    }
    memcpy(packed_term(c, c->term_count), term.limb,
           PAIRED_TERM_LIMBS * sizeof(mp_limb_t));
    ref_mul(&c->product, &c->product, &term, &c->mod);
    ++c->term_count;
    ++c->position;
}

static void recover_two_packed(ref_batch *c)
{
    size_t start = c->position - c->term_count;
    ref_residue term;
    memcpy(term.limb, packed_term(c, c->recovery - start),
           PAIRED_TERM_LIMBS * sizeof(mp_limb_t));
    int result = divisor(c, &term);
    if (result < 0) {
        /* A saturated paired term can hide distinct factors behind
         * opposite signs. Recompute each admitted prime separately. */
        uint32_t record = c->plan->two[c->recovery];
        uint32_t prime = ref_continuation_prime(record);
        uint32_t other = ref_partner(
            record, ref_wheel_center(prime, c->plan->paired_wheel));
        direct_term(c, &term, prime);
        result = divisor(c, &term);
        c->saturated |= result < 0;
        if (result <= 0 && other) {
            direct_term(c, &term, other);
            result = divisor(c, &term);
            c->saturated |= result < 0;
        }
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
    if ((c->phase == REF_TWO || c->phase == REF_TWO_RECOVERY) &&
        c->plan->paired_wheel == 630 && c->mod.size == PAIRED_TERM_LIMBS &&
        c->mod.prac_headroom) {
        if (c->phase == REF_TWO) {
            stage_two_packed(c);
        } else {
            recover_two_packed(c);
        }
        return;
    }
    ref_curve_action_standard(c);
}
