#ifndef FACTOR_REFERENCE_ECM_TEAM_H
#define FACTOR_REFERENCE_ECM_TEAM_H

#include "transport.h"

#define REF_MAX_WORKERS 16u

typedef struct ref_team ref_team;

/* The caller owns the team and its immutable borrowed plan. Calls on a team
 * do not overlap except ref_team_cancel during ref_team_step. */
ref_team *ref_team_create(unsigned workers);
void ref_team_destroy(ref_team *team);
/* For polynomial waits, the stepping thread alone may call this poll. */
int ref_team_set_poll(ref_team *team, ref_poll poll, void *opaque);
uint64_t ref_team_wide_work(const ref_team *team);
/* Retained immutable table capacity, counted once per idle team. */
uint64_t ref_team_rns_table_bytes(const ref_team *team);
uint64_t ref_team_discarded_wide_work(const ref_team *team);
int ref_team_begin_bytes(ref_team *team, const ref_plan *plan,
                         const unsigned char *n, size_t nbytes,
                         const uint64_t *sigmas, size_t count);
/* The stepping thread calls the borrowed source in assignment order. Each
 * wave begins stage one only after its setup actions finish. The caller must
 * preserve source lifetime through drain or abandonment. */
int ref_team_begin_source_bytes(ref_team *team, const ref_plan *plan,
    const unsigned char *n, size_t nbytes, ref_curve_source source, void *opaque,
    size_t count);
/* Polynomial builds accept the same ordered source protocol for translated
 * cubic charts. A Dickson degree-three plan is required. */
int ref_team_begin_translated_source_bytes(ref_team *team, const ref_plan *plan,
    const unsigned char *n, size_t nbytes, ref_translated_source source,
    void *opaque, size_t count);
typedef enum {
    REF_CHART_MONTGOMERY = 0,
    REF_CHART_TRANSLATED = 1,
    REF_CHART_SUYAMA = 2,
} ref_chart_model;

/* Each record has a model byte, a terminal ref_source_status byte and
 * four nbytes-wide big-endian fields.
 * A curve supplies X, Z, a24 for Montgomery or X, Z, alpha, beta for cubic.
 * A factor supplies its divisor in the first field. The other fields are
 * ignored on that record. A Suyama record has status REF_SOURCE_CURVE and
 * one big-endian sigma (6 through UINT64_MAX) in the entire payload.
 * Keep the record buffer immutable through drain or abandonment. */
int ref_team_begin_charts_bytes(ref_team *team, const ref_plan *plan,
    const unsigned char *n, size_t nbytes, const unsigned char *records,
    size_t records_bytes, size_t count);
ref_status ref_team_step(ref_team *team, unsigned actions, unsigned millis,
                         ref_progress *progress);
void ref_team_cancel(ref_team *team);
void ref_team_abandon(ref_team *team);
size_t ref_team_factor_bytes(const ref_team *team,
                             unsigned char out[REF_INTEGER_BYTES]);
unsigned ref_team_peak_workers(const ref_team *team);
uint64_t ref_team_discarded_actions(const ref_team *team);

#endif
