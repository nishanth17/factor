/* curve-package owns construction and the checked quotient map. reference
 * ECM owns both ECM stages after receiving the resulting Montgomery
 * chart. */
#include "f2_source.h"
#include "transport.h"
#include "packet.h"
#include "f2.h"

#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#define REF_F2_MAX_BYTES 48u
/* Match the retained duplicate checker in the curve-package packet. */
#define REF_F2_MAX_CURVES 1024u

/* Auxiliary reuse, lazy preparation, cached terms and inverse-first. */
#define REF_F2_AUX_FLAGS (1u | 2u | 4u | 16u)

enum f2_source_phase { F2_BEGIN, F2_CONSTRUCTION, F2_EDWARDS, F2_MONTGOMERY, F2_HISTORY };

struct ref_f2_source {
    b4_context *arithmetic;
    b4_f2_context *engine;
    b4_value n;
    unsigned char modulus[REF_F2_MAX_BYTES];
    ref_f2_family family;
    enum f2_source_phase phase;
    uint32_t offset, stride;
    size_t index, prefix;
    uint64_t prior_work;
    ref_f2_source_progress progress;
};

unsigned ref_f2_source_abi(void)
{
    return 1;
}

void ref_f2_source_destroy(ref_f2_source *source)
{
    if (!source) return;
    if (source->engine) b4_f2_destroy(source->engine);
    if (source->arithmetic) b4_destroy(source->arithmetic);
    free(source);
}

void ref_f2_source_read(const ref_f2_source *source, ref_f2_source_progress *progress)
{
    *progress = source->progress;
}

static ref_source_status start_phase(ref_f2_source *source, enum f2_source_phase phase,
                                     int status)
{
    if (status) return status == -2 ? REF_SOURCE_ALLOCATION : REF_SOURCE_ERROR;
    source->phase = phase;
    source->prior_work = 0;
    return REF_SOURCE_PENDING;
}

static b4_value atom_view(const b4_atom *atom)
{
    return (b4_value){atom->data, atom->size};
}

static void import_atom(mpz_ptr out, const b4_atom *atom)
{
    mpz_import(out, atom->size, 1, 1, 0, 0, atom->data);
}

static ref_source_status start_quotient(ref_f2_source *source)
{
    b4_atom point[4], d;
    b4_value fields[4];
    for (unsigned i = 0; i < 4; ++i) {
        if (b4_f2_setup_get(source->engine, i + 6, &point[i])) return REF_SOURCE_ERROR;
        fields[i] = atom_view(&point[i]);
    }
    if (b4_f2_setup_get(source->engine, 10, &d)) return REF_SOURCE_ERROR;
    int status = b4_f2_quotient_map_begin(source->engine, source->n, atom_view(&d), fields, 1);
    return start_phase(source, F2_MONTGOMERY, status);
}

static ref_source_status check_chart(ref_f2_source *source, bool replay,
                                     mpz_ptr x, mpz_ptr z, mpz_ptr a24)
{
    b4_atom px, pz, coefficient;
    if (b4_f2_kummer_get(source->engine, 5, &coefficient) ||
        b4_f2_kummer_get(source->engine, 10, &px) ||
        b4_f2_kummer_get(source->engine, 11, &pz)) {
        return REF_SOURCE_ERROR;
    }
    const b4_value fields[] = {source->n, atom_view(&px), atom_view(&pz), atom_view(&coefficient)};
    unsigned long long incurred;
    int status = b4_f2_checks_run(source->engine, fields, 4, &incurred);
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

static ref_source_status setup_action(ref_f2_source *source, bool replay,
                                      mpz_ptr x, mpz_ptr z, mpz_ptr a24, mpz_ptr factor)
{
    b4_f2_context *engine = source->engine;
    if (source->phase == F2_BEGIN) {
        /* Unsigned wrap implements the permutation modulo 2^32. Promote the
         * parameter before adding one to keep the upper endpoint. */
        uint32_t value = source->offset + source->stride * (uint32_t)source->index;
        uint64_t parameter = (uint64_t)value + 1;
        if (source->family == REF_F2_CD) {
            return start_phase(source, F2_MONTGOMERY,
                b4_f2_cd_setup_begin(engine, source->n, parameter, 1));
        }
        return start_phase(source, F2_CONSTRUCTION,
            b4_f2_setup_begin(engine, source->index, parameter, 1));
    }
    if (source->phase == F2_HISTORY) return check_chart(source, replay, x, z, a24);

    /* One curve-package action leaves a cooperative clock/cancellation boundary
 * in reference ECM even during initial auxiliary multiplication or prefix
 * replay. */
    int status = b4_f2_step(engine, 1, 1);
    b4_f2_info info;
    if (b4_f2_info_get(engine, &info) || info.work < source->prior_work) return REF_SOURCE_ERROR;
    source->progress.work += info.work - source->prior_work;
    source->prior_work = info.work;
    if (status == -3 || info.status == 5) return REF_SOURCE_CANCELLED;
    if (status < 0) return REF_SOURCE_ERROR;
    if (info.status == 1) return REF_SOURCE_PENDING;
    if (info.status == 3) {
        b4_atom atom;
        int result = source->phase == F2_MONTGOMERY
            ? b4_f2_kummer_get(engine, 4, &atom) : b4_f2_setup_get(engine, 11, &atom);
        if (result) return REF_SOURCE_ERROR;
        import_atom(factor, &atom);
        return REF_SOURCE_FACTOR;
    }
    /* curve-package retries a singular starting chart at the next parameter. */
    if (info.status == 4) return REF_SOURCE_SKIP;
    if (info.status != 2) return REF_SOURCE_ERROR;
    if (source->phase == F2_CONSTRUCTION) {
        return start_phase(source, F2_EDWARDS, b4_f2_setup_map(engine));
    }
    if (source->phase == F2_EDWARDS) return start_quotient(source);
    source->phase = F2_HISTORY;
    return REF_SOURCE_PENDING;
}

static ref_source_status supply(void *opaque, size_t index,
                                mpz_ptr x, mpz_ptr z, mpz_ptr a24, mpz_ptr factor)
{
    ref_f2_source *source = opaque;
    bool replay = source->index < source->prefix;
    if ((!replay && source->index != source->prefix + index) || (replay && index)) {
        return REF_SOURCE_ERROR;
    }
    if (replay) ++source->progress.replay_actions;
    ref_source_status status = setup_action(source, replay, x, z, a24, factor);
    if (status == REF_SOURCE_SKIP || status == REF_SOURCE_CURVE) {
        ++source->index;
        source->phase = F2_BEGIN;
        /* Replay populates the original history using the original order.
         * Completed attempts never run either ECM stage again. */
        return replay ? REF_SOURCE_PENDING : status;
    }
    return replay && status == REF_SOURCE_FACTOR ? REF_SOURCE_ERROR : status;
}

static int create_source(ref_f2_source **out, const unsigned char *n, size_t width,
                         ref_f2_family family, uint32_t offset, uint32_t stride,
                         size_t count, size_t prefix)
{
    if (!out) return REF_ECM_ERROR;
    *out = NULL;
    if (!n || !width || width > REF_F2_MAX_BYTES || !n[0] || !(n[width - 1] & 1) ||
        !(stride & 1) || count > REF_F2_MAX_CURVES || prefix >= count ||
        (family != REF_F2_SUYAMA11_QUOTIENT && family != REF_F2_GKL4_QUOTIENT &&
         family != REF_F2_CD)) return REF_ECM_ERROR;
    ref_f2_source *source = calloc(1, sizeof(*source));
    if (!source) return REF_ECM_ALLOCATION;
    source->arithmetic = b4_create();
    if (source->arithmetic) source->engine = b4_f2_create(source->arithmetic);
    if (!source->engine) {
        ref_f2_source_destroy(source);
        return REF_ECM_ALLOCATION;
    }
    memcpy(source->modulus, n, width);
    source->n = (b4_value){source->modulus, width};
    source->family = family;
    source->prefix = prefix;
    source->offset = offset;
    source->stride = stride;
    int status = family == REF_F2_CD ? 0 :
        b4_f2_aux_configure(source->engine, source->n, family, offset, stride, REF_F2_AUX_FLAGS);
    if (!status) {
        *out = source;
        return 0;
    }
    ref_f2_source_destroy(source);
    return status == -2 ? REF_ECM_ALLOCATION : REF_ECM_ERROR;
}

int ref_f2_source_begin(ref_f2_source **out, ref_batch *batch, const ref_plan *plan,
                        const unsigned char *n, size_t width, ref_f2_family family,
                        uint32_t offset, uint32_t stride, size_t count, size_t prefix)
{
    int status = create_source(out, n, width, family, offset, stride, count, prefix);
    if (status) return status;
    if (ref_batch_begin_source_bytes(batch, plan, n, width, supply, *out, count - prefix)) {
        ref_f2_source_destroy(*out);
        *out = NULL;
        return REF_ECM_ERROR;
    }
    return 0;
}

int ref_f2_team_begin(ref_f2_source **out, ref_team *team, const ref_plan *plan,
                     const unsigned char *n, size_t width, ref_f2_family family,
                     uint32_t offset, uint32_t stride, size_t count, size_t prefix)
{
    int status = create_source(out, n, width, family, offset, stride, count, prefix);
    if (status) return status;
    if (ref_team_begin_source_bytes(team, plan, n, width, supply, *out, count - prefix)) {
        ref_f2_source_destroy(*out);
        *out = NULL;
        return REF_ECM_ERROR;
    }
    return 0;
}
