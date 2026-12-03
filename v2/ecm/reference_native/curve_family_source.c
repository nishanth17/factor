/* curve-package owns construction and the checked quotient map. reference
 * ECM owns both ECM stages after receiving the resulting Montgomery
 * chart. */
#include "curve_family_source.h"
#include "transport.h"
#include "packet.h"
#include "curve_family.h"

#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#define REF_CURVE_FAMILY_MAX_BYTES 48u
/* Match the retained duplicate checker in the curve-package packet. */
#define REF_CURVE_FAMILY_MAX_CURVES 1024u

/* Auxiliary reuse, lazy preparation, cached terms and inverse-first. */
#define REF_CURVE_FAMILY_AUX_FLAGS (1u | 2u | 4u | 16u)

enum curve_family_source_phase { CURVE_FAMILY_BEGIN, CURVE_FAMILY_CONSTRUCTION, CURVE_FAMILY_EDWARDS, CURVE_FAMILY_MONTGOMERY, CURVE_FAMILY_HISTORY };

struct ref_curve_family_source {
    ecm_context *arithmetic;
    ecm_curve_family_context *engine;
    ecm_value n;
    unsigned char modulus[REF_CURVE_FAMILY_MAX_BYTES];
    ref_source_family family;
    enum curve_family_source_phase phase;
    uint32_t offset, stride;
    size_t index, prefix;
    uint64_t prior_work;
    ref_curve_family_source_progress progress;
};

unsigned ref_curve_family_source_abi(void)
{
    return 1;
}

void ref_curve_family_source_destroy(ref_curve_family_source *source)
{
    if (!source) return;
    if (source->engine) ecm_curve_family_destroy(source->engine);
    if (source->arithmetic) ecm_destroy(source->arithmetic);
    free(source);
}

void ref_curve_family_source_read(const ref_curve_family_source *source, ref_curve_family_source_progress *progress)
{
    *progress = source->progress;
}

static ref_source_status start_phase(ref_curve_family_source *source, enum curve_family_source_phase phase,
                                     int status)
{
    if (status) return status == -2 ? REF_SOURCE_ALLOCATION : REF_SOURCE_ERROR;
    source->phase = phase;
    source->prior_work = 0;
    return REF_SOURCE_PENDING;
}

static ecm_value atom_view(const ecm_atom *atom)
{
    return (ecm_value){atom->data, atom->size};
}

static void import_atom(mpz_ptr out, const ecm_atom *atom)
{
    mpz_import(out, atom->size, 1, 1, 0, 0, atom->data);
}

static ref_source_status start_quotient(ref_curve_family_source *source)
{
    ecm_atom point[4], d;
    ecm_value fields[4];
    for (unsigned i = 0; i < 4; ++i) {
        if (ecm_curve_family_setup_get(source->engine, i + 6, &point[i])) return REF_SOURCE_ERROR;
        fields[i] = atom_view(&point[i]);
    }
    if (ecm_curve_family_setup_get(source->engine, 10, &d)) return REF_SOURCE_ERROR;
    int status = ecm_curve_family_quotient_map_begin(source->engine, source->n, atom_view(&d), fields, 1);
    return start_phase(source, CURVE_FAMILY_MONTGOMERY, status);
}

static ref_source_status check_chart(ref_curve_family_source *source, bool replay,
                                     mpz_ptr x, mpz_ptr z, mpz_ptr a24)
{
    ecm_atom px, pz, coefficient;
    if (ecm_curve_family_kummer_get(source->engine, 5, &coefficient) ||
        ecm_curve_family_kummer_get(source->engine, 10, &px) ||
        ecm_curve_family_kummer_get(source->engine, 11, &pz)) {
        return REF_SOURCE_ERROR;
    }
    const ecm_value fields[] = {source->n, atom_view(&px), atom_view(&pz), atom_view(&coefficient)};
    unsigned long long incurred;
    int status = ecm_curve_family_checks_run(source->engine, fields, 4, &incurred);
    source->progress.work += incurred;
    if (status == 4) {
        ++source->progress.duplicates;
        return REF_SOURCE_SKIP;
    }
    if (status) return status == -2 ? REF_SOURCE_ALLOCATION : REF_SOURCE_ERROR;
    if (!replay) {
        import_atom(x, &px);
        import_atom(z, &pz);
        import_atom(a24, &coefficient);
    }
    return REF_SOURCE_CURVE;
}

static ref_source_status setup_action(ref_curve_family_source *source, bool replay,
                                      mpz_ptr x, mpz_ptr z, mpz_ptr a24, mpz_ptr factor)
{
    ecm_curve_family_context *engine = source->engine;
    if (source->phase == CURVE_FAMILY_BEGIN) {
        /* Unsigned wrap implements the permutation modulo 2^32. Promote the
         * parameter before adding one to keep the upper endpoint. */
        uint32_t value = source->offset + source->stride * (uint32_t)source->index;
        uint64_t parameter = (uint64_t)value + 1;
        if (source->family == REF_CURVE_FAMILY_CD) {
            return start_phase(source, CURVE_FAMILY_MONTGOMERY,
                ecm_curve_family_cd_setup_begin(engine, source->n, parameter, 1));
        }
        return start_phase(source, CURVE_FAMILY_CONSTRUCTION,
            ecm_curve_family_setup_begin(engine, source->index, parameter, 1));
    }
    if (source->phase == CURVE_FAMILY_HISTORY) return check_chart(source, replay, x, z, a24);

    /* One curve-package action leaves a cooperative clock/cancellation boundary
 * in reference ECM even during initial auxiliary multiplication or prefix
 * replay. */
    int status = ecm_curve_family_step(engine, 1, 1);
    ecm_curve_family_info info;
    if (ecm_curve_family_info_get(engine, &info) || info.work < source->prior_work) return REF_SOURCE_ERROR;
    source->progress.work += info.work - source->prior_work;
    source->prior_work = info.work;
    if (status == -3 || info.status == 5) return REF_SOURCE_CANCELLED;
    if (status < 0) return REF_SOURCE_ERROR;
    if (info.status == 1) return REF_SOURCE_PENDING;
    if (info.status == 3) {
        ecm_atom atom;
        int result = source->phase == CURVE_FAMILY_MONTGOMERY
            ? ecm_curve_family_kummer_get(engine, 4, &atom) : ecm_curve_family_setup_get(engine, 11, &atom);
        if (result) return REF_SOURCE_ERROR;
        import_atom(factor, &atom);
        return REF_SOURCE_FACTOR;
    }
    /* curve-package retries a singular starting chart at the next parameter. */
    if (info.status == 4) return REF_SOURCE_SKIP;
    if (info.status != 2) return REF_SOURCE_ERROR;
    if (source->phase == CURVE_FAMILY_CONSTRUCTION) {
        return start_phase(source, CURVE_FAMILY_EDWARDS, ecm_curve_family_setup_map(engine));
    }
    if (source->phase == CURVE_FAMILY_EDWARDS) return start_quotient(source);
    source->phase = CURVE_FAMILY_HISTORY;
    return REF_SOURCE_PENDING;
}

static ref_source_status supply(void *opaque, size_t index,
                                mpz_ptr x, mpz_ptr z, mpz_ptr a24, mpz_ptr factor)
{
    ref_curve_family_source *source = opaque;
    bool replay = source->index < source->prefix;
    if ((!replay && source->index != source->prefix + index) || (replay && index)) {
        return REF_SOURCE_ERROR;
    }
    if (replay) ++source->progress.replay_actions;
    ref_source_status status = setup_action(source, replay, x, z, a24, factor);
    if (status == REF_SOURCE_SKIP || status == REF_SOURCE_CURVE) {
        ++source->index;
        source->phase = CURVE_FAMILY_BEGIN;
        /* Replay populates the original history using the original order.
         * Completed attempts never run either ECM stage again. */
        return replay ? REF_SOURCE_PENDING : status;
    }
    return replay && status == REF_SOURCE_FACTOR ? REF_SOURCE_ERROR : status;
}

static int create_source(ref_curve_family_source **out, const unsigned char *n, size_t width,
                         ref_source_family family, uint32_t offset, uint32_t stride,
                         size_t count, size_t prefix)
{
    if (!out) return REF_ECM_ERROR;
    *out = NULL;
    if (!n || !width || width > REF_CURVE_FAMILY_MAX_BYTES || !n[0] || !(n[width - 1] & 1) ||
        !(stride & 1) || count > REF_CURVE_FAMILY_MAX_CURVES || prefix >= count ||
        (family != REF_CURVE_FAMILY_SUYAMA11_QUOTIENT && family != REF_CURVE_FAMILY_GKL4_QUOTIENT &&
         family != REF_CURVE_FAMILY_CD)) return REF_ECM_ERROR;
    ref_curve_family_source *source = calloc(1, sizeof(*source));
    if (!source) return REF_ECM_ALLOCATION;
    source->arithmetic = ecm_create();
    if (source->arithmetic) source->engine = ecm_curve_family_create(source->arithmetic);
    if (!source->engine) {
        ref_curve_family_source_destroy(source);
        return REF_ECM_ALLOCATION;
    }
    memcpy(source->modulus, n, width);
    source->n = (ecm_value){source->modulus, width};
    source->family = family;
    source->prefix = prefix;
    source->offset = offset;
    source->stride = stride;
    int status = family == REF_CURVE_FAMILY_CD ? 0 :
        ecm_curve_family_aux_configure(source->engine, source->n, family, offset, stride, REF_CURVE_FAMILY_AUX_FLAGS);
    if (!status) {
        *out = source;
        return 0;
    }
    ref_curve_family_source_destroy(source);
    return status == -2 ? REF_ECM_ALLOCATION : REF_ECM_ERROR;
}

int ref_curve_family_source_begin(ref_curve_family_source **out, ref_batch *batch, const ref_plan *plan,
                        const unsigned char *n, size_t width, ref_source_family family,
                        uint32_t offset, uint32_t stride, size_t count, size_t prefix)
{
    int status = create_source(out, n, width, family, offset, stride, count, prefix);
    if (status) return status;
    if (ref_batch_begin_source_bytes(batch, plan, n, width, supply, *out, count - prefix)) {
        ref_curve_family_source_destroy(*out);
        *out = NULL;
        return REF_ECM_ERROR;
    }
    return 0;
}

int ref_curve_family_team_begin(ref_curve_family_source **out, ref_team *team, const ref_plan *plan,
                     const unsigned char *n, size_t width, ref_source_family family,
                     uint32_t offset, uint32_t stride, size_t count, size_t prefix)
{
    int status = create_source(out, n, width, family, offset, stride, count, prefix);
    if (status) return status;
    if (ref_team_begin_source_bytes(team, plan, n, width, supply, *out, count - prefix)) {
        ref_curve_family_source_destroy(*out);
        *out = NULL;
        return REF_ECM_ERROR;
    }
    return 0;
}
