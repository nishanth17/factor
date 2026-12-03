#include "curve.h"

#include <stdlib.h>
#include <string.h>

#include "../polynomial_native/f3.h"

unsigned ref_wide_codecs(void)
{
    unsigned capabilities = f3_simd_capabilities();
    unsigned rns = capabilities & 4u ?
        (1u << REF_WIDE_RNS) | (1u << REF_WIDE_RNS_RADIX4) |
        (1u << REF_WIDE_RNS_MONTGOMERY_CRT) | (1u << REF_WIDE_RNS_SHORT_MONTGOMERY_CRT) |
        (1u << REF_WIDE_RNS_LATE_SHORT_MONTGOMERY_CRT) | (1u << REF_WIDE_RNS_SHORT_ROOT_PROJECTION) : 0u;
    unsigned roots_c = capabilities & 1u ? 1u << REF_WIDE_ROOTS_C : 0u;
    unsigned roots_neon = capabilities & 2u ?
        (1u << REF_WIDE_ROOTS_NEON) | (1u << REF_WIDE_CODEC_ROOTS_NEON) : 0u;
    return 1u | (capabilities << 1) | rns | roots_c | roots_neon;
}

int ref_plan_wide_defaults(const ref_plan *plan, f3_options *options)
{
    if (!plan || !plan->wheel || !options) return REF_ECM_ERROR;
    bool rns = ref_wide_uses_rns(plan->codec);
    bool direct = plan->codec == REF_WIDE_DIRECT || rns;
    *options = (f3_options){
        .evaluation = direct,
        .middle_cutoff = 32,
        .decode_window = direct,
        .tree_layout = rns ? F3_TREE_COMPACT : F3_TREE_NESTED,
    };
    return 0;
}

int ref_plan_set_wide_options(ref_plan *plan, const f3_options *options)
{
    if (!plan || !plan->wheel || plan->wide_options || !f3_valid_options(options) ||
        ((plan->dickson3 || plan->square13) && options->giant_reuse)) return REF_ECM_ERROR;
    plan->wide_options = malloc(sizeof(*options));
    if (!plan->wide_options) return REF_ECM_ALLOCATION;
    *plan->wide_options = *options;
    return 0;
}

bool ref_wide_matches(const ref_batch *batch, const ref_plan *plan)
{
    if (!batch->wide_custom && !plan->wide_options) return true;
    f3_options defaults;
    const f3_options *options = plan->wide_options;
    if (!options) {
        ref_plan_wide_defaults(plan, &defaults);
        options = &defaults;
    }
    return f3_matches_options(batch->wide, options);
}

static int should_stop(void *opaque)
{
    ref_batch *batch = opaque;
    return atomic_load(&batch->cancelled) ||
           (batch->poll && batch->poll(batch->poll_data));
}

static void export_fixed(unsigned char *bytes, size_t width, mpz_srcptr value)
{
    size_t count = (mpz_sizeinbase(value, 2) + 7) / 8;
    memset(bytes, 0, width);
    mpz_export(bytes + width - count, NULL, 1, 1, 1, 0, value);
}

/* Cross the stage boundary with canonical X, Z and curve coefficients.
 * The polynomial owner reuses buffers on the same modulus without
 * sharing mutable point or transform state across worker lanes. */
ref_status ref_wide_begin(ref_batch *batch)
{
    const ref_plan *plan = batch->plan;
    size_t width = (mpz_sizeinbase(batch->n, 2) + 7) / 8;
    unsigned char bytes[3][REF_WIDE_INTEGER_BYTES];
    if (!batch->wide) {
        export_fixed(bytes[0], width, batch->n);
        f3_options defaults;
        const f3_options *options = plan->wide_options;
        if (!options) {
            ref_plan_wide_defaults(plan, &defaults);
            options = &defaults;
        }
        batch->wide = f3_create(bytes[0], width, options, should_stop, batch);
        if (!batch->wide) {
            return REF_ECM_ALLOCATION;
        }
        static const unsigned execution[] = {
            0, 1, 2, F3_DIRECT_MODE, F3_RNS_MODE, 3, 4, 5, F3_RNS_RADIX4_MODE,
            F3_RNS_MONTGOMERY_CRT_MODE, F3_RNS_SHORT_MONTGOMERY_CRT_MODE,
            F3_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE, F3_RNS_SHORT_ROOT_PROJECTION_MODE,
        };
        if ((batch->rns_tables && f3_bind_rns_tables(batch->wide, batch->rns_tables) != F3_OK) ||
            f3_poll_mode(batch->wide, 1) != F3_OK ||
            f3_execution(batch->wide, execution[plan->codec]) != F3_OK) {
            ref_wide_release(batch);
            return REF_ECM_ERROR;
        }
        batch->wide_codec = plan->codec;
        batch->wide_custom = plan->wide_options != NULL;
    }

    mpz_ptr temporary = batch->scratch[0];
    ref_decode(temporary, &batch->point.x, &batch->mod);
    export_fixed(bytes[0], width, temporary);
    ref_decode(temporary, &batch->point.z, &batch->mod);
    export_fixed(bytes[1], width, temporary);
    int status;
    if (batch->translated_source) {
        unsigned char beta[REF_WIDE_INTEGER_BYTES];
        ref_decode(temporary, &batch->translated.alpha, &batch->mod);
        export_fixed(bytes[2], width, temporary);
        ref_decode(temporary, &batch->translated.beta, &batch->mod);
        export_fixed(beta, width, temporary);
        status = f3_begin_translated_cubic(batch->wide, bytes[0], bytes[1], bytes[2], beta,
                                            plan->b1, plan->wide_b2, plan->wheel, plan->block);
    } else {
        ref_decode(temporary, &batch->a24.encoded, &batch->mod);
        export_fixed(bytes[2], width, temporary);
        status = plan->square13 ?
            f3_begin_square13(batch->wide, bytes[0], bytes[1], bytes[2],
                              plan->b1, plan->wide_b2, plan->wheel, plan->block) :
            f3_begin_extended(batch->wide, bytes[0], bytes[1], bytes[2],
                              plan->b1, plan->wide_b2, plan->wheel, plan->block,
                              plan->dickson3 ? 3 : 1);
    }
    if (status == F3_OK) {
        return REF_ECM_MORE;
    }
    if (status == F3_CANCELLED) {
        return REF_ECM_CANCELLED;
    }
    return status == F3_ALLOC ? REF_ECM_ALLOCATION : REF_ECM_ERROR;
}

ref_status ref_wide_step(ref_batch *batch)
{
    int status = f3_advance(batch->wide, 1, 1);
    switch (status) {
    case F3_OK:
        return REF_ECM_MORE;
    case F3_FACTOR: {
        size_t width = (mpz_sizeinbase(batch->n, 2) + 7) / 8;
        unsigned char bytes[REF_WIDE_INTEGER_BYTES];
        if (f3_factor(batch->wide, bytes, width) != F3_OK) {
            return REF_ECM_ERROR;
        }
        mpz_import(batch->factor, width, 1, 1, 1, 0, bytes);
        return REF_ECM_FACTOR;
    }
    case F3_SATURATED:
        batch->saturated = true;
        return REF_ECM_MISS;
    case F3_COMPLETE:
        return REF_ECM_MISS;
    case F3_CANCELLED:
        return REF_ECM_CANCELLED;
    case F3_ALLOC:
        return REF_ECM_ALLOCATION;
    default:
        return REF_ECM_ERROR;
    }
}

uint64_t ref_batch_wide_work(const ref_batch *batch)
{
    /* The pinned polynomial counter at index zero measures incurred arithmetic
 * work. It stays separate from the outer batch's cooperative action
 * counter. */
    return batch && batch->wide ? f3_counter(batch->wide, 0) : 0;
}

void ref_wide_release(ref_batch *batch)
{
    f3_destroy(batch->wide);
    batch->wide = NULL;
}
