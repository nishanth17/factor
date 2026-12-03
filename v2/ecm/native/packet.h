/* Factor's optional scalar ECM packet. All integers use canonical unsigned BE. */
#ifndef FACTOR_ECM_PACKET_H
#define FACTOR_ECM_PACKET_H
#include <stddef.h>
#define ECM_NATIVE_MAX_WORKERS 16

typedef struct ecm_context ecm_context;
typedef struct { const unsigned char *data; size_t size; } ecm_value;
typedef struct {
    const unsigned char *code;
    const unsigned char *masks;
    size_t code_size, masks_size;
    unsigned slots, output;
} ecm_record;
typedef struct {
    unsigned char x[128], z[128], guard[128];
    size_t x_size, z_size, guard_size;
    unsigned completed;
} ecm_output;

unsigned ecm_abi(void);
unsigned ecm_team_max_workers(void);
unsigned ecm_limb_division(void);
unsigned ecm_wide_remainder(void);
unsigned ecm_coalesced_unit_yields(void);
unsigned ecm_slice_actions(void);
typedef struct ecm_omp_team ecm_omp_team;
unsigned ecm_omp_whole_kernel(void);
ecm_omp_team *ecm_omp_create(void);
int ecm_omp_shutdown(ecm_omp_team *team);
void ecm_omp_destroy(ecm_omp_team *team);
unsigned long long ecm_omp_counter(ecm_omp_team *team, unsigned kind);
unsigned ecm_omp_participants(ecm_omp_team *team);
/* Idle-only completed slice/curve counts by OpenMP rank, including caller. */
unsigned long long ecm_omp_activity(ecm_omp_team *team, unsigned rank,
                                    unsigned field);
void ecm_omp_cancel(ecm_omp_team *team);
int ecm_omp_reset(ecm_omp_team *team);
int ecm_omp_inject(ecm_omp_team *team, int create_at, int job_at, unsigned pause);
void ecm_omp_wait(ecm_omp_team *team, unsigned waiting);
void ecm_omp_release(ecm_omp_team *team);
int ecm_omp_step(ecm_omp_team *team, ecm_context *const *contexts, size_t count,
                unsigned workers, unsigned schedule, unsigned chunk,
                unsigned milliseconds, unsigned actions, int *statuses,
                unsigned *actual_workers);
const char *ecm_gmp_version(void);
typedef struct {
    unsigned long long birth, rss, user, system;
} ecm_root_observation;
/* 0=observed childless root, 1=use full tree provider, negative=errno. */
int ecm_observe_root(int pid, ecm_root_observation *output);
ecm_context *ecm_create(void);
void ecm_destroy(ecm_context *ctx);
void ecm_abort(ecm_context *ctx);
int ecm_ladder(ecm_context *ctx, unsigned abi, ecm_value n, ecm_value x,
              ecm_value z, ecm_value a24, ecm_value scalar);
int ecm_records(ecm_context *ctx, unsigned abi, ecm_value n, ecm_value x,
               ecm_value z, ecm_value a24, const ecm_record *records, size_t count);
/* 0=yield, 1=done, -1=invalid; clocks include this process's native threads. */
int ecm_step(ecm_context *ctx, unsigned milliseconds, unsigned actions);
/* Internal C-team boundary; cancel is an optional C11 atomic unsigned. */
int ecm_slice(ecm_context *ctx, unsigned long long wall_end,
             unsigned long long cpu_end, unsigned actions, const void *cancel);
int ecm_ready(const ecm_context *ctx);
/* Per-context deterministic test clocks, copied and bounded; zero counts
 * restore real clocks. No Python callbacks or global clock replacement. */
int ecm_test_clocks(ecm_context *ctx, const unsigned long long *wall, size_t nw,
                    const unsigned long long *cpu, size_t nc);
unsigned ecm_test_clock_reads(const ecm_context *ctx, unsigned kind);
typedef struct ecm_pthread_team ecm_pthread_team;
unsigned ecm_pthread(void);
ecm_pthread_team *ecm_pthread_create(void);
int ecm_pthread_shutdown(ecm_pthread_team *team);
void ecm_pthread_destroy(ecm_pthread_team *team);
/* Creates, joins, dispatched generations and worker generation entries. */
unsigned long long ecm_pthread_counter(ecm_pthread_team *team, unsigned kind);
/* Idle-only metrics. Fields0..11 retain the validated sampled-clock layout;
 * 12=completed slice tasks,13=completed curves,14=opaque pthread identity.
 * rank==ECM_NATIVE_MAX_WORKERS selects aggregate diagnostic fields. */
unsigned long long ecm_pthread_diagnostic(ecm_pthread_team *team,
                                         unsigned rank, unsigned field);
int ecm_pthread_measure(ecm_pthread_team *team, unsigned enabled);
unsigned ecm_pthread_participants(ecm_pthread_team *team);
void ecm_pthread_cancel(ecm_pthread_team *team);
int ecm_pthread_reset(ecm_pthread_team *team);
/* Dynamic=0, static cyclic chunks=1. Each generation drains before return;
 * fixed workers join on shutdown/close, including partial creation failure.
 * -2=create failure/unavailable, -3=cancelled, -4=worker failure. */
int ecm_pthread_step(ecm_pthread_team *team, ecm_context *const *contexts,
                    size_t count, unsigned workers, unsigned schedule,
                    unsigned chunk, unsigned milliseconds, unsigned actions,
                    int *statuses, unsigned *actual_workers);
/* Deterministic per-owner fault/gate controls; -1 disables each failure.
 * No process-global hooks and no Python callback inside a C worker. */
int ecm_pthread_inject(ecm_pthread_team *team, int create_at, int job_at,
                      unsigned pause);
void ecm_pthread_wait(ecm_pthread_team *team, unsigned waiting);
void ecm_pthread_release(ecm_pthread_team *team);
/* Legacy stage-one control: only1/2/4workers. Whole owners use the APIs above.
 * schedule: 0=dynamic,1=static,2=guided, all chunk1. Scalar builds refuse.
 * All contexts must be distinct. Return only after the OpenMP region drains.
 * -2=team unavailable/size mismatch, -1=invalid, 0=checked statuses written.
 */
unsigned ecm_openmp(void);
int ecm_team_step(ecm_context *const *contexts, size_t count, unsigned workers,
                 unsigned schedule, unsigned milliseconds, unsigned actions,
                 int *statuses, unsigned *actual_workers);
int ecm_result(const ecm_context *ctx, ecm_output *output);
/* Whole-curve ordinary-mpz owner. Metadata is immutable and copied once. */
typedef struct ecm_prime_block ecm_prime_block;
typedef struct ecm_catalogue ecm_catalogue;
typedef struct ecm_block_index ecm_block_index;
enum {
    ECM_SEGMENT_COMPLETE = 1, ECM_SEGMENT_METADATA = 2,
    ECM_SEGMENT_QUANTUM = 3, ECM_SEGMENT_CHILDREN = 4,
    ECM_SEGMENT_RSS = 5, ECM_SEGMENT_OBSERVER_ERROR = 6,
    ECM_SEGMENT_CANCELLED = 7, ECM_SEGMENT_FRONTIER = 8
};
typedef struct {
    int pid;
    unsigned rss_limited;
    unsigned long long birth, wall_ns, cpu_ns, rss;
} ecm_segment_policy;
typedef struct {
    unsigned reason, observations, waves, refills;
    int error;
    unsigned long long rss, wall_end, cpu_end, metadata_work, work[32];
} ecm_segment_info;
ecm_block_index *ecm_index_create(void);
int ecm_index_destroy(ecm_block_index *index);
int ecm_index_add(ecm_block_index *index, ecm_prime_block *block,
                  unsigned long long b1, unsigned long long b2);
int ecm_index_configure(ecm_block_index *index, ecm_catalogue *plain,
                        ecm_catalogue *chain, unsigned autoload,
                        unsigned long long memory_cap);
unsigned long long ecm_index_stat(const ecm_block_index *index, unsigned field);
ecm_prime_block *ecm_index_get(const ecm_block_index *index,
                              unsigned long long b1, unsigned long long b2,
                              unsigned long long bound, unsigned long long lo,
                              unsigned long long hi, unsigned chain);
int ecm_curve_attach_index(ecm_context *ctx, ecm_block_index *index);
int ecm_curve_attach_index_hint(ecm_context *ctx, ecm_block_index *index,
                              unsigned chain);
/* 3=an actual resource observation stopped before further metadata/math. */
int ecm_curve_autofeed(ecm_context *ctx, const ecm_segment_policy *policy,
                       ecm_segment_info *info);
unsigned long long ecm_curve_work(const ecm_context *ctx);
unsigned long long ecm_curve_metadata_work(const ecm_context *ctx);
/* Internal coordinator helpers perform actual root observation and clocks.
 * They never execute Python callbacks or count thread CPU a second time. */
int ecm_segment_start(const ecm_segment_policy *policy, unsigned workers,
                       ecm_segment_info *info);
int ecm_segment_observe(const ecm_segment_policy *policy, ecm_segment_info *info);
int ecm_segment(ecm_context *ctx, unsigned actions,
                 const ecm_segment_policy *policy, ecm_segment_info *info);
int ecm_pthread_segment(ecm_pthread_team *team, ecm_context *const *contexts,
                         size_t count, unsigned workers, unsigned schedule,
                         unsigned chunk, unsigned actions, int *statuses,
                         unsigned *actual_workers,
                         const ecm_segment_policy *policy, ecm_segment_info *info);
int ecm_omp_segment(ecm_omp_team *team, ecm_context *const *contexts,
                     size_t count, unsigned workers, unsigned schedule,
                     unsigned chunk, unsigned actions, int *statuses,
                     unsigned *actual_workers,
                     const ecm_segment_policy *policy, ecm_segment_info *info);
typedef int (*ecm_segment_dispatch)(void *, ecm_context *const *, size_t,
                                    unsigned, unsigned, unsigned, unsigned,
                                    unsigned, int *, unsigned *,
                                    unsigned long long, unsigned long long);
/* Both native backends use identical coordinator frontiers and observations. */
int ecm_team_segment(void *team, ecm_segment_dispatch dispatch,
                      ecm_context *const *contexts, size_t count,
                      unsigned workers, unsigned schedule, unsigned chunk,
                      unsigned actions, int *statuses, unsigned *actual,
                      const ecm_segment_policy *policy, ecm_segment_info *info);
typedef struct {
    unsigned long long prime, power, reserve;
    ecm_record fast, unit;
} ecm_curve_unit;
typedef struct {
    unsigned phase, done, setup_done, chain_chunks, chain_replays, boundary;
    unsigned need, chain, strict_state, operation;
    unsigned long long b1, b2, center, distance, replay_power;
    unsigned long long left, next, hi, work, setup_ops, stage_one_ops, stage_two_ops;
    size_t index, powers_count, baby_count, terms_count, replay_index, recovery;
    unsigned long long phase_ns[3];
} ecm_curve_info;
typedef struct { unsigned char data[128]; size_t size; } ecm_atom;
/* Exactness hook: 1=limb path, 0=ordinary fallback, -1=invalid input. */
int ecm_test_product(ecm_context *ctx, ecm_value a, ecm_value b,
                     unsigned negative_a, unsigned negative_b,
                     unsigned alias, ecm_atom *output);
unsigned ecm_whole_ecm(void);
ecm_prime_block *ecm_block_create(unsigned long long lo, unsigned long long hi,
                               unsigned long long bound, unsigned chain,
                               const ecm_curve_unit *units, size_t count);
int ecm_block_destroy(ecm_prime_block *block);
int ecm_block_prepare(ecm_prime_block *block, unsigned long long b1,
                      unsigned long long b2);
/* Data-only native preparation. Catalogue records have independent scalar and
 * coordinate-frontier proofs; generated blocks prove complete prime coverage.
 * The bounded portable codec uses explicit little-endian 64-bit integers. */
ecm_catalogue *ecm_catalogue_create(const unsigned char *data, size_t size);
void ecm_catalogue_destroy(ecm_catalogue *catalogue);
ecm_prime_block *ecm_block_generate(ecm_catalogue *catalogue,
                                  unsigned long long lo, unsigned long long hi,
                                  unsigned long long bound, unsigned chain);
size_t ecm_block_count(const ecm_prime_block *block);
size_t ecm_block_bytes(const ecm_prime_block *block);
int ecm_block_encode(const ecm_prime_block *block, unsigned char *data, size_t size);
ecm_prime_block *ecm_block_decode(ecm_catalogue *catalogue,
                                unsigned long long lo, unsigned long long hi,
                                unsigned long long bound, unsigned chain,
                                const unsigned char *data, size_t size);
int ecm_curve_begin(ecm_context *ctx, ecm_value n, ecm_value sigma,
                    unsigned long long b1, unsigned long long b2,
                    unsigned chunk, unsigned gcd_batch, unsigned segment);
int ecm_curve_feed(ecm_context *ctx, ecm_prime_block *block);
int ecm_curve_info_get(const ecm_context *ctx, ecm_curve_info *info);
/* Canonical fields: a24, value X/Z, replay X/Z, product, factor,
 * baby X/Z, terms, giant X/Z, previous X/Z. No partial arithmetic exports. */
int ecm_curve_get(const ecm_context *ctx, unsigned field, size_t index, ecm_atom *out);
int ecm_curve_power(const ecm_context *ctx, size_t index, unsigned long long *pair);
/* Restore complete canonical actions; speculative scratch is discarded. */
int ecm_curve_restore(ecm_context *ctx, const ecm_curve_info *info,
                      const ecm_value *fields, const ecm_value *baby,
                      const ecm_value *terms, ecm_prime_block *powers,
                      ecm_prime_block *block);
int ecm_curve_options(ecm_context *ctx, unsigned atomic_actions, unsigned phase_clocks);
/* Inert per-owner deterministic failure/cancellation hooks. Zero disables. */
int ecm_curve_faults(ecm_context *ctx, unsigned preparation_failure,
                     unsigned cancel_after_actions);
void ecm_curve_cancel(ecm_context *ctx);
#endif
