/* Share setup, stage one, and the unprepared continuations with the
 * fused image. Only tagged plans use the fixed-wheel descriptors. */
#include "curve_arm64_fused210.c"
#include "repacked630.h"
#include "repacked630_table.h"

enum { REPACKED_PORTABLE = 2, REPACKED_PACKED };

static int recover_baby_denominators(ref_batch *c)
{
    ref_point first = c->point, second;
    ref_double(&second, &c->point, &c->a24, &c->mod);
    ref_point *previous = &first, *current = &second;
    if (divisor(c, &previous->z) > 0) {
        return 1;
    }
    for (unsigned offset = 2; offset <= REF_REPACKED_SPAN; ++offset) {
        if (divisor(c, &current->z) > 0) {
            return 1;
        }
        if (offset < REF_REPACKED_SPAN) {
            ref_difference_add(previous, current, &c->point, previous, &c->mod);
            ref_point *swap = previous;
            previous = current;
            current = swap;
        }
    }
    return -1;
}

static int normalize_repacked_babies(ref_batch *c, const ref_residue *omitted)
{
    ref_point *points = c->baby + 1;
    ref_residue prefix[REF_REPACKED_BABIES];
    prefix[0] = points[0].z;
    for (unsigned i = 1; i < REF_REPACKED_BABIES; ++i) {
        ref_mul(&prefix[i], &prefix[i - 1], &points[i].z, &c->mod);
    }

    /* Include omitted denominators in the same unit check as the
     * dense table. Saturation must replay every offset in order. */
    ref_residue total;
    ref_mul(&total, &prefix[REF_REPACKED_BABIES - 1], omitted, &c->mod);
    mpz_ptr inverse = c->scratch[0];
    ref_decode(inverse, &total, &c->mod);
    if (!mpz_invert(inverse, inverse, c->n)) {
        return divisor(c, &total) > 0 ? 1 : recover_baby_denominators(c);
    }

    ref_residue carry, reciprocal;
    if (!ref_encode(&carry, inverse, &c->mod)) {
        c->status = REF_ECM_ERROR;
        return -1;
    }
    ref_mul(&carry, &carry, omitted, &c->mod);
    for (unsigned i = REF_REPACKED_BABIES - 1; i > 0; --i) {
        ref_mul(&reciprocal, &carry, &prefix[i - 1], &c->mod);
        ref_mul(&points[i].x, &points[i].x, &reciprocal, &c->mod);
        ref_mul(&carry, &carry, &points[i].z, &c->mod);
    }
    ref_mul(&points[0].x, &points[0].x, &carry, &c->mod);
    return 0;
}

static void setup_repacked_two(ref_batch *c)
{
    c->term_count = 0;
    c->product = c->mod.one;
    c->center = c->giant_count = 0;
    c->phase = REF_TWO;
    c->group_end = c->mod.size == PAIRED_TERM_LIMBS && c->mod.prac_headroom
        ? REPACKED_PACKED : REPACKED_PORTABLE;

    /* Two rolling points cover every denominator. Only the reduced
     * residues are needed by the affine terms. */
    ref_point first = c->point, second;
    ref_double(&second, &c->point, &c->a24, &c->mod);
    c->baby[1] = first;
    ref_residue omitted = c->mod.one;
    ref_point *previous = &first, *current = &second;
    for (unsigned offset = 2; offset <= REF_REPACKED_SPAN; ++offset) {
        unsigned slot = ref_repacked_slots[offset];
        if (slot) {
            c->baby[slot] = *current;
        } else {
            ref_mul(&omitted, &omitted, &current->z, &c->mod);
        }
        if (offset == REF_REPACKED_WHEEL / 2) {
            ref_double(&c->step, current, &c->a24, &c->mod);
        }
        if (offset < REF_REPACKED_SPAN) {
            ref_difference_add(previous, current, &c->point, previous, &c->mod);
            ref_point *swap = previous;
            previous = current;
            current = swap;
        }
    }

    int result = normalize_repacked_babies(c, &omitted);
    if (result == 0) {
        result = divisor(c, &c->step.z);
    }
    if (result > 0) {
        complete(c, true, 2);
    } else {
        c->direct = result < 0;
    }
}

static void prepare_repacked_giants(ref_batch *c, uint32_t first)
{
    if (c->center && c->center + REF_REPACKED_WHEEL == first) {
        next_giant(c);
    } else {
        uint32_t multiple = first / REF_REPACKED_WHEEL;
        ref_multiply(&c->giant, &c->step, multiple, &c->a24, &c->mod);
        ref_multiply(&c->previous, &c->step, multiple - 1, &c->a24, &c->mod);
        c->center = first;
        if (multiple > 1) {
            int result = divisor(c, &c->previous.z);
            if (result > 0) {
                complete(c, true, 2);
                return;
            }
            if (result < 0) {
                c->direct = true;
                return;
            }
        }
    }

    uint32_t last = ref_repacked_center(c->plan->two[c->plan->two_count - 1]);
    unsigned count = (last - first) / REF_REPACKED_WHEEL + 1;
    if (count > REF_GIANT_BLOCK) {
        count = REF_GIANT_BLOCK;
    }
    c->giants[0] = c->giant;
    for (unsigned i = 1; i < count; ++i) {
        next_giant(c);
        c->giants[i] = c->giant;
    }

    int result = normalize(c, c->giants, count);
    if (result > 0) {
        complete(c, true, 2);
        return;
    }
    c->direct = result < 0;
    c->giant_first = first;
    c->giant_count = count;
}

static uint32_t repacked_first_prime(uint32_t record, uint32_t center, unsigned offset)
{
    return record & REF_REPACKED_LOWER ? center - offset : center + offset;
}

static bool repacked_both_signs(uint32_t record)
{
    const uint32_t both = REF_REPACKED_LOWER | REF_REPACKED_UPPER;
    return (record & both) == both;
}

static void stage_two_repacked(ref_batch *c, bool packed)
{
    size_t group = packed ? PACKED_GCD_BATCH : REF_GCD_BATCH;
    if (c->position == c->plan->two_count || c->term_count == group) {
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
    uint32_t center = ref_repacked_center(record);
    unsigned offset = ref_repacked_offset(record);
    if (!c->direct && (!c->giant_count || center > c->center)) {
        prepare_repacked_giants(c, center);
        if (c->phase != REF_TWO || c->status != REF_ECM_MORE) {
            return;
        }
    }

    ref_residue term;
    if (c->direct) {
        direct_term(c, &term, repacked_first_prime(record, center, offset));
        if (repacked_both_signs(record)) {
            ref_residue upper;
            direct_term(c, &upper, center + offset);
            ref_mul(&term, &term, &upper, &c->mod);
        }
    } else {
        unsigned giant = (center - c->giant_first) / REF_REPACKED_WHEEL;
        const ref_residue *gx = &c->giants[giant].x;
        const ref_residue *bx = &c->baby[ref_repacked_slots[offset]].x;
        if (packed) {
            ref_paired_term4_arm64(c->product.limb, packed_term(c, c->term_count),
                gx->limb, bx->limb, c->mod.n.limb, c->mod.negative_inverse);
            ++c->term_count;
            ++c->position;
            return;
        }
        ref_sub(&term, gx, bx, &c->mod);
    }

    if (packed) {
        memcpy(packed_term(c, c->term_count), term.limb,
               PAIRED_TERM_LIMBS * sizeof(mp_limb_t));
    } else {
        c->terms[c->term_count] = term;
    }
    ref_mul(&c->product, &c->product, &term, &c->mod);
    ++c->term_count;
    ++c->position;
}

static void recover_repacked_two(ref_batch *c, bool packed)
{
    size_t slot = c->recovery - (c->position - c->term_count);
    ref_residue term;
    if (packed) {
        memcpy(term.limb, packed_term(c, slot), PAIRED_TERM_LIMBS * sizeof(mp_limb_t));
    } else {
        term = c->terms[slot];
    }
    int result = divisor(c, &term);
    if (result < 0) {
        /* A saturated affine comparison can contain a factor on
         * either sign. Test every admitted sign separately. */
        uint32_t record = c->plan->two[c->recovery];
        uint32_t center = ref_repacked_center(record);
        unsigned offset = ref_repacked_offset(record);
        direct_term(c, &term, repacked_first_prime(record, center, offset));
        result = divisor(c, &term);
        c->saturated |= result < 0;
        if (result <= 0 && repacked_both_signs(record)) {
            direct_term(c, &term, center + offset);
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

void ref_repacked630_curve_action(ref_batch *c)
{
    if (c->phase == REF_TWO_SETUP && ref_is_repacked(c->plan)) {
        setup_repacked_two(c);
        return;
    }
    /* The ordinary continuation stores zero or one after setup. The
     * stage-one use of this field ends before either phase below. */
    if (c->group_end >= REPACKED_PORTABLE) {
        if (c->phase == REF_TWO) {
            stage_two_repacked(c, c->group_end == REPACKED_PACKED);
            return;
        }
        if (c->phase == REF_TWO_RECOVERY) {
            recover_repacked_two(c, c->group_end == REPACKED_PACKED);
            return;
        }
    }
    ref_fused210_curve_action(c);
}
