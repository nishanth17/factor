#include "curve.h"

#include <string.h>

#include "../polynomial_native/f3.h"

unsigned ref_wide_codecs(void)
{
    unsigned capabilities = f3_simd_capabilities();
    unsigned rns = capabilities & 4u ? 1u << REF_WIDE_RNS : 0u;
    return 1u | (capabilities << 1) | rns;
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

/* Cross the stage boundary with canonical X, Z and a24. The polynomial
 * owner can reuse buffers for later curves on the same modulus without
 * sharing mutable point or transform state across worker lanes. */
ref_status ref_wide_begin(ref_batch *batch)
{
    const ref_plan *plan = batch->plan;
    size_t width = (mpz_sizeinbase(batch->n, 2) + 7) / 8;
    unsigned char bytes[3][REF_WIDE_INTEGER_BYTES];
    if (!batch->wide) {
        export_fixed(bytes[0], width, batch->n);
        bool direct = plan->codec >= REF_WIDE_DIRECT;
        const f3_options options = {
            .evaluation = direct,
            .middle_cutoff = 32,
            .decode_window = direct,
            .tree_layout = plan->codec == REF_WIDE_RNS ?
                F3_TREE_COMPACT : F3_TREE_NESTED,
        };
        batch->wide = f3_create(bytes[0], width, &options, should_stop, batch);
        if (!batch->wide) {
            return REF_ECM_ALLOCATION;
        }
        unsigned execution = plan->codec;
        if (direct) {
            execution = plan->codec == REF_WIDE_RNS ? F3_RNS_MODE : F3_DIRECT_MODE;
        }
        if (f3_poll_mode(batch->wide, 1) != F3_OK ||
            f3_execution(batch->wide, execution) != F3_OK) {
            ref_wide_release(batch);
            return REF_ECM_ERROR;
        }
        batch->wide_codec = plan->codec;
    }

    mpz_ptr temporary = batch->scratch[0];
    ref_decode(temporary, &batch->point.x, &batch->mod);
    export_fixed(bytes[0], width, temporary);
    ref_decode(temporary, &batch->point.z, &batch->mod);
    export_fixed(bytes[1], width, temporary);
    ref_decode(temporary, &batch->a24.encoded, &batch->mod);
    export_fixed(bytes[2], width, temporary);

    int status = f3_begin_extended(batch->wide, bytes[0], bytes[1], bytes[2],
                                   plan->b1, plan->wide_b2, plan->wheel, plan->block,
                                   plan->dickson3 ? 3 : 1);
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
    /* The pinned F3 counter at index zero measures incurred arithmetic work.
     * It stays separate from the outer batch's cooperative action counter. */
    return batch && batch->wide ? f3_counter(batch->wide, 0) : 0;
}

void ref_wide_release(ref_batch *batch)
{
    f3_destroy(batch->wide);
    batch->wide = NULL;
}
