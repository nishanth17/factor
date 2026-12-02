#include "edwards_source.h"

#include <stdbool.h>
#include <stdlib.h>

#include "plan.h"

enum edwards_field { D, A, X, Y, Z, EDWARDS_FIELDS };

struct ref_edwards_source {
    const unsigned char *records;
    size_t width, count;
    mpz_t n, fields[EDWARDS_FIELDS], delta, plus, minus, inverse;
};

unsigned ref_edwards_source_abi(void)
{
    return 1;
}

void ref_edwards_source_destroy(ref_edwards_source *source)
{
    if (!source) return;
    for (size_t i = 0; i < EDWARDS_FIELDS; ++i) {
        mpz_clear(source->fields[i]);
    }
    mpz_clears(source->n, source->delta, source->plus,
               source->minus, source->inverse, NULL);
    free(source);
}

static int create_source(ref_edwards_source **out, const unsigned char *n,
    size_t width, const unsigned char *records, size_t bytes, size_t count)
{
    if (!out) return REF_ECM_ERROR;
    *out = NULL;
    if (!n || !width || width > REF_INTEGER_BYTES || !n[0] ||
        !(n[width - 1] & 1) || !records || !count || count > REF_MAX_CURVES ||
        bytes != count * EDWARDS_FIELDS * width) {
        return REF_ECM_ERROR;
    }
    ref_edwards_source *source = calloc(1, sizeof(*source));
    if (!source) return REF_ECM_ALLOCATION;
    mpz_inits(source->n, source->delta, source->plus,
              source->minus, source->inverse, NULL);
    for (size_t i = 0; i < EDWARDS_FIELDS; ++i) {
        mpz_init(source->fields[i]);
    }
    mpz_import(source->n, width, 1, 1, 0, 0, n);
    source->records = records;
    source->width = width;
    source->count = count;
    *out = source;
    return 0;
}

static ref_source_status supply(void *opaque, size_t index, mpz_ptr x,
    mpz_ptr z, mpz_ptr a24, mpz_ptr factor)
{
    ref_edwards_source *source = opaque;
    if (index >= source->count) return REF_SOURCE_ERROR;
    const size_t width = source->width;
    const unsigned char *record = source->records + index * EDWARDS_FIELDS * width;
    mpz_srcptr n = source->n;
    mpz_t *fields = source->fields;
    for (size_t i = 0; i < EDWARDS_FIELDS; ++i) {
        mpz_import(fields[i], width, 1, 1, 0, 0, record + i * width);
        if (mpz_cmp(fields[i], n) >= 0) return REF_SOURCE_ERROR;
    }

    mpz_sub(source->delta, fields[A], fields[D]);
    mpz_add(source->plus, fields[Z], fields[Y]);
    mpz_sub(source->minus, fields[Z], fields[Y]);
    mpz_set_ui(source->inverse, 6);
    const mpz_srcptr guards[] = {
        source->inverse, fields[A], fields[D], source->delta,
        fields[X], fields[Z], source->minus, source->plus,
    };
    /* A later guard can still identify a proper divisor after an earlier
     * guard saturates. Use the same order as the checked affine map. */
    bool saturated = false;
    for (size_t i = 0; i < sizeof(guards) / sizeof(*guards); ++i) {
        mpz_gcd(factor, guards[i], n);
        if (mpz_cmp(factor, n) == 0) saturated = true;
        else if (mpz_cmp_ui(factor, 1) != 0) return REF_SOURCE_FACTOR;
    }
    if (saturated) return REF_SOURCE_SATURATED;

    /* The Edwards-to-Montgomery map has X:Z = (Z+Y):(Z-Y).
     * Keeping that projective scale saves the point inversion. The
     * doubling coefficient a24 = a/(a-d) still requires a unit inverse. */
    mpz_mod(x, source->plus, n);
    mpz_mod(z, source->minus, n);
    if (!mpz_invert(source->inverse, source->delta, n)) return REF_SOURCE_ERROR;
    mpz_mul(a24, fields[A], source->inverse);
    mpz_mod(a24, a24, n);
    return REF_SOURCE_CURVE;
}

int ref_edwards_batch_begin(ref_edwards_source **out, ref_batch *batch,
    const ref_plan *plan, const unsigned char *n, size_t width,
    const unsigned char *records, size_t bytes, size_t count)
{
    int status = create_source(out, n, width, records, bytes, count);
    if (status) return status;
    if (ref_batch_begin_source_bytes(batch, plan, n, width, supply, *out, count)) {
        ref_edwards_source_destroy(*out);
        *out = NULL;
        return REF_ECM_ERROR;
    }
    return 0;
}

int ref_edwards_team_begin(ref_edwards_source **out, ref_team *team,
    const ref_plan *plan, const unsigned char *n, size_t width,
    const unsigned char *records, size_t bytes, size_t count)
{
    int status = create_source(out, n, width, records, bytes, count);
    if (status) return status;
    if (ref_team_begin_source_bytes(team, plan, n, width, supply, *out, count)) {
        ref_edwards_source_destroy(*out);
        *out = NULL;
        return REF_ECM_ERROR;
    }
    return 0;
}
