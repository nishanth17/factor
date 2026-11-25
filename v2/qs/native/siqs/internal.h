#ifndef FACTOR_NATIVE_SIQS_INTERNAL_H
#define FACTOR_NATIVE_SIQS_INTERNAL_H
#include "siqs.h"
#include <gmp.h>
#include <pthread.h>
#include <stdatomic.h>

#ifndef NQS_MEDIUM_GRAY_VECTOR
#define NQS_MEDIUM_GRAY_VECTOR 0
#endif
#ifndef NQS_MEDIUM_GRAY_TRACE
#define NQS_MEDIUM_GRAY_TRACE 0
#endif
#ifndef NQS_QUAD_REPORT_QUERIES
#define NQS_QUAD_REPORT_QUERIES 0
#endif
#ifndef NQS_REPORT_QUAD_TRACE
#define NQS_REPORT_QUAD_TRACE 0
#endif
_Static_assert(NQS_MEDIUM_GRAY_VECTOR == 0 || NQS_MEDIUM_GRAY_VECTOR == 1,
               "medium Gray vector is a boolean build option");
_Static_assert(NQS_QUAD_REPORT_QUERIES == 0 || NQS_QUAD_REPORT_QUERIES == 1,
               "quad report queries is a boolean build option");
#ifndef NQS_COMPACT_ATOM_STORAGE
#define NQS_COMPACT_ATOM_STORAGE 0
#endif
_Static_assert(NQS_COMPACT_ATOM_STORAGE == 0 || NQS_COMPACT_ATOM_STORAGE == 1,
               "compact atom storage is a boolean build option");
#define NQS_MAX_A 20
#define NQS_BLOCK 32768U
#define NQS_NONE UINT32_MAX
#define NQS_MAX_FACTORS 96
#define NQS_SPARSE_REPORTS 64U
#define NQS_SPLIT_GROUP_WORDS 32U
#ifndef NQS_WIDE_SPARSE_SCAN
#define NQS_WIDE_SPARSE_SCAN 0
#endif
_Static_assert(NQS_WIDE_SPARSE_SCAN == 0 || NQS_WIDE_SPARSE_SCAN == 1,
               "wide sparse scan is a boolean build option");
#ifndef NQS_MATRIX_CACHE
#define NQS_MATRIX_CACHE 0
#endif
#ifndef NQS_MATRIX_D1
#define NQS_MATRIX_D1 0
#endif
#ifndef NQS_D1_TABLE4
#define NQS_D1_TABLE4 0
#endif
#ifndef NQS_D1_TABLE8
#define NQS_D1_TABLE8 0
#endif
#ifndef NQS_REPORT_RESIEVE
#define NQS_REPORT_RESIEVE 0
#endif
#ifndef NQS_REPORT_INVERSE
#define NQS_REPORT_INVERSE 0
#endif
#ifndef NQS_BATCHED_RESIEVE
#define NQS_BATCHED_RESIEVE 0
#endif
#ifndef NQS_COMPACT_QUERY
#define NQS_COMPACT_QUERY 0
#endif
#ifndef NQS_LARGE_RECOVERY_QUEUE
#define NQS_LARGE_RECOVERY_QUEUE 0
#endif
#ifndef NQS_SHORT_CYCLE_FACTORS
#define NQS_SHORT_CYCLE_FACTORS 0
#endif
#ifndef NQS_NB1_FULL_FIRST
#define NQS_NB1_FULL_FIRST 0
#endif
#ifndef NQS_NB1_FULL_TRACE
#define NQS_NB1_FULL_TRACE 0
#endif
_Static_assert(NQS_NB1_FULL_FIRST == 0 || NQS_NB1_FULL_FIRST == 1,
               "NB1 full-first is a boolean build option");
#ifndef NQS_SMALL_SPLIT_SINK
#define NQS_SMALL_SPLIT_SINK 0
#endif
#ifndef NQS_MEDIUM_SPLIT_SINK
#define NQS_MEDIUM_SPLIT_SINK 0
#endif
#ifndef NQS_SMALL_CREDIT
#define NQS_SMALL_CREDIT 0
#endif
#ifndef NQS_SMALL_INVERSE
#define NQS_SMALL_INVERSE 0
#endif
#ifndef NQS_PRESIEVE_PERIOD6
#define NQS_PRESIEVE_PERIOD6 0
#endif
#ifndef NQS_PRESIEVE_POWER16
#define NQS_PRESIEVE_POWER16 0
#endif
_Static_assert(NQS_PRESIEVE_PERIOD6 == 0 || NQS_PRESIEVE_PERIOD6 == 48
               || NQS_PRESIEVE_PERIOD6 == 192,
               "period-six initialization supports 48 or192 byte stores");
_Static_assert(NQS_PRESIEVE_POWER16 == 0 || NQS_PRESIEVE_POWER16 == 48
               || NQS_PRESIEVE_POWER16 == 192,
               "power16 initialization supports 48 or192 byte stores");
_Static_assert(!NQS_PRESIEVE_PERIOD6 || !NQS_PRESIEVE_POWER16,
               "select one small-prime initializer");
#define NQS_PRESIEVE_STORE_BYTES (NQS_PRESIEVE_PERIOD6 ? NQS_PRESIEVE_PERIOD6 \
                                 : NQS_PRESIEVE_POWER16)
#define NQS_PRESIEVE_MODULUS (NQS_PRESIEVE_POWER16 ? 48U : 6U)
#ifndef NQS_WORD_ROOTS
#define NQS_WORD_ROOTS 0
#endif
#ifndef NQS_ACTIVE_GRAY_ROWS
#define NQS_ACTIVE_GRAY_ROWS 0
#endif
_Static_assert(NQS_ACTIVE_GRAY_ROWS == 0 || NQS_ACTIVE_GRAY_ROWS == 1,
               "active Gray rows is a boolean build option");
#define NQS_GRAY_INCREMENT_ROWS(poly) \
    ((poly)->factors - (uint32_t)NQS_ACTIVE_GRAY_ROWS)
#ifndef NQS_WIDE_WORD_ROOTS
#define NQS_WIDE_WORD_ROOTS 0
#endif
#ifndef NQS_WIDE_DIRECT
#define NQS_WIDE_DIRECT 0
#endif
#ifndef NQS_BRANCHFREE_HITS
#define NQS_BRANCHFREE_HITS 0
#endif
#ifndef NQS_GROUP_HIT_FILTER
#define NQS_GROUP_HIT_FILTER 0
#endif
#ifndef NQS_CARRIED_MEDIUM
#define NQS_CARRIED_MEDIUM 0
#endif
#ifndef NQS_SCORE_EXIT
#define NQS_SCORE_EXIT 0
#endif
#ifndef NQS_PACKED_HIT_COUNT
#define NQS_PACKED_HIT_COUNT 0
#endif
#ifndef NQS_HOIST_AUDIT
#define NQS_HOIST_AUDIT 0
#endif
#ifndef NQS_EUCLID_INVERSE
#define NQS_EUCLID_INVERSE 0
#endif
#ifndef NQS_SPARSE_HIT_COMPARE
#define NQS_SPARSE_HIT_COMPARE 0
#endif
#ifndef NQS_BOUNDED_WIDE_HITS
#define NQS_BOUNDED_WIDE_HITS 0
#endif
#ifndef NQS_FULL_FIRST_HITS
#define NQS_FULL_FIRST_HITS 0
#endif
#ifndef NQS_UNROLL_ROOT_QUARTERS
#define NQS_UNROLL_ROOT_QUARTERS 0
#endif

#ifndef NQS_PREPARATION_TIMINGS
#define NQS_PREPARATION_TIMINGS 0
#endif
#ifndef NQS_RECOVERY_TIMINGS
#define NQS_RECOVERY_TIMINGS 0
#endif
#ifndef NQS_DLP_BASE2_REJECT
#define NQS_DLP_BASE2_REJECT 0
#endif
#ifndef NQS_DLP_BASE2_TRACE
#define NQS_DLP_BASE2_TRACE 0
#endif
#ifndef NQS_CAPTURE_COFACTORS
#define NQS_CAPTURE_COFACTORS 0
#endif
#ifndef NQS_WORD_ECM
#define NQS_WORD_ECM 0
#endif
#ifndef NQS_GENERATED_WORD_ECM
#define NQS_GENERATED_WORD_ECM 0
#endif
#ifndef NQS_GENERATED_WORD_LADDER
#define NQS_GENERATED_WORD_LADDER 0
#endif
#ifndef NQS_GENERATED_SHARED_BABIES
#define NQS_GENERATED_SHARED_BABIES 0
#endif
#ifndef NQS_GENERATED_CROSS_PRODUCTS
#define NQS_GENERATED_CROSS_PRODUCTS 0
#endif
#ifndef NQS_GENERATED_COMPACT_PLAN
#define NQS_GENERATED_COMPACT_PLAN 0
#endif
#ifndef NQS_GENERATED_FIXED_SETUP
#define NQS_GENERATED_FIXED_SETUP 0
#endif
#ifndef NQS_GENERATED_SETUP_CERTIFICATES
#define NQS_GENERATED_SETUP_CERTIFICATES 32
#endif
_Static_assert(NQS_GENERATED_SETUP_CERTIFICATES == 8
               || NQS_GENERATED_SETUP_CERTIFICATES == 32,
               "generated setup supports eight or32 certificates");
#ifndef NQS_GENERATED_WORD_CURVES
#define NQS_GENERATED_WORD_CURVES 8
#endif
_Static_assert(NQS_GENERATED_WORD_CURVES >= 1 && NQS_GENERATED_WORD_CURVES <= 32,
               "generated word ECM supports one through 32 curves");
#ifndef NQS_A_POOL_SIZE
#define NQS_A_POOL_SIZE 0
#endif
_Static_assert(NQS_A_POOL_SIZE == 0
               || (NQS_A_POOL_SIZE >= 128 && NQS_A_POOL_SIZE <= 4096),
               "A-prime pool must be legacy or lie in 128..4096");
_Static_assert(NQS_SMALL_CREDIT >= 0 && NQS_SMALL_CREDIT <= 255,
               "small-prime credit must lie in 0..255");

typedef struct {
    uint64_t reciprocal;
    uint32_t radix64, radix128;
} nqs_word_modulus;
_Static_assert(sizeof(nqs_word_modulus) == 16
               && offsetof(nqs_word_modulus, radix128) == 12,
               "three-word reduction must reuse descriptor padding");

typedef struct {
    uint32_t *prime, *sqrt, *reciprocal, count, medium, small, trial;
    uint32_t *block_shift;
    uint32_t *small_inverse;
    uint8_t *logp, *large_weights;
    uint32_t large_groups, single_hit_group, two_hit_group;
    uint64_t split_groups[NQS_SPLIT_GROUP_WORDS];
    nqs_word_modulus *word_moduli;
    uint32_t score_min_log;
} nqs_base;

typedef struct {
    mpz_t a, b, c, terms[NQS_MAX_A], tmp, quotient;
    uint32_t indices[NQS_MAX_A], factors, gray, q2;
    uint32_t defer_large, large_pending, large_subtract;
    uint32_t *root1, *root2, *increments;
#if NQS_ACTIVE_GRAY_ROWS
    uint32_t increment_rows;
#endif
    uint64_t split_groups[NQS_SPLIT_GROUP_WORDS];
} nqs_poly;

typedef struct {
    mpz_t u;
    nqs_factor *factors;
    uint64_t lp1, lp2;
#if NQS_COMPACT_ATOM_STORAGE
    /* Atomic candidates have at most NQS_MAX_FACTORS distinct entries.
     * Keep the format tag in the original count/sign footprint. Wide row
     * counts and all exponents remain u32; their range is independent. */
    uint16_t count, compact_factors;
    uint32_t sign;
#else
    uint32_t count, sign;
#endif
} nqs_atom;
#if NQS_COMPACT_ATOM_STORAGE
_Static_assert(NQS_MAX_FACTORS <= UINT16_MAX,
               "atomic factor counts must fit their retained field");
_Static_assert(offsetof(nqs_atom, sign) == offsetof(nqs_atom, count) + 4,
               "the format tag must share the original count footprint");
#endif
#include "atom_storage.h"
typedef struct {
    mpz_t u, square;
    nqs_factor *factors;
    uint32_t count, sign;
} nqs_row;
typedef struct {
    uint64_t prime, stamp;
    uint32_t parent, edge, component, size;
} nqs_vertex;
/* Generic hits store FB index:offset in two u16 fields. Compressed global
 * hits store weight:group-lane:offset with registered 16..18-bit offsets;
 * per-group ends recover the FB index. Layout is private and immutable. */
typedef uint32_t nqs_hit;
typedef struct {
    mpz_t remaining, u;
    nqs_factor factors[NQS_MAX_FACTORS];
    uint32_t count, sign, offset, norm_bits;
} nqs_candidate;
typedef struct { uint64_t x, z; } nqs_ecm_point;
typedef struct {
    nqs_ecm_point baby[8];
    uint64_t terms[32];
    uint64_t totals[5];
    /* Keep the original 424-byte prefix stable for comparison executors. */
    uint64_t baby_products[8];
} nqs_ecm_workspace;
typedef struct {
    nqs_context *ctx;
    nqs_poly poly;
    uint8_t *interval, *sieve;
    uint16_t *report_ids;
    uint64_t *report_bits;
    uint32_t sparse_offsets[NQS_SPARSE_REPORTS];
    uint8_t small_sink[128];
    uint16_t *medium_roots;
    uint32_t medium_next_block;
    uint64_t medium_carried_groups;
    uint16_t remaining_scores[NQS_SPARSE_REPORTS];
    uint64_t score_counts[6];
    uint32_t global_hits, sparse, report_origin;
    uint32_t interval_width, offset_bits, offset_mask;
    nqs_hit *hits;
    uint32_t hit_count[16], hit_capacity, hit_stride;
    uint32_t *group_ends, direct_groups, large_vectors;
    /* Only registered vector groups may retain interval-relative roots.
     * Scalar crossover/tail groups keep canonical polynomial roots. */
    uint32_t interval_roots;
    uint64_t root_vectors, root_scalar;
    uint64_t resieve_vectors, resieve_scalar;
    uint64_t valid_reports;
    nqs_candidate *candidates;
    uint32_t candidate_capacity, candidate_initialized, candidate_count;
    mpz_t value, check, power, product;
    uint64_t random;
#if NQS_GENERATED_WORD_ECM
    /* Fixed per-worker storage survives every polynomial/cofactor. */
    nqs_ecm_workspace cofactor_workspace;
#endif
} nqs_worker;

typedef struct {
    _Atomic uint64_t families, polynomials, blocks, reports, positions;
    _Atomic uint64_t full, slp, dlp, rejected, verification_failures;
    _Atomic uint64_t collection_ns, postprocess_ns;
} nqs_counts;

struct nqs_context {
    nqs_config config;
    nqs_base base;
    mpz_t n, kn, target_a, factor;
    char error[192];
    uint32_t multiplier, q2;
    uint64_t large_bound, dlp_bound, base_square;
    _Atomic unsigned stop;
    _Atomic unsigned status, collection_done, workers_active;
    _Atomic unsigned finished, failure_claimed;
    _Atomic unsigned debug_hold_workers;
    uint32_t parked_workers;
    _Atomic uint64_t next_family, polynomial_tickets;
    nqs_counts counts;
    pthread_t coordinator;
    uint32_t started, joined;
    uint32_t debug_stop_blocks;
    uint32_t debug_audit_recovery;
    _Atomic uint64_t audited_reports, certified_primes;
    _Atomic uint64_t rejected_certified_primes, primality_fallbacks;
    _Atomic uint64_t global_polynomials, sparse_polynomials;
    _Atomic uint64_t dense_blocks, classic_blocks;
    _Atomic uint64_t root_vectors, root_scalar;
    _Atomic uint64_t resieve_vectors, resieve_scalar;
    uint32_t debug_stop_resieve;
    uint32_t debug_stop_credit;
    _Atomic uint64_t credit_checked, credit_rejected, credit_fallback;
    uint32_t debug_word_observer, debug_word_fallback;
    _Atomic uint64_t word_families, gmp_families;
    uint64_t matrix_cached_runs, matrix_cached_xors;
    pthread_mutex_t mutex;
    pthread_cond_t condition;
    nqs_atom *atoms;
    nqs_row *rows;
    nqs_vertex *vertices;
    uint32_t atom_count, atom_capacity, row_count, row_capacity;
    uint32_t vertex_count, vertex_capacity, row_target;
    uint32_t *atom_hash, *vertex_hash, hash_capacity;
    uint32_t *exponents, *path;
    uint64_t cycle_stamp;
    nqs_lanczos_stats lanczos;
    uint64_t debug_lanczos_stop;
    _Atomic unsigned debug_hold_lanczos, debug_lanczos_ready;
    _Atomic uint64_t hit_groups_checked, hit_groups_skipped;
    _Atomic uint64_t score_counts[6];
    _Atomic uint64_t compared_hit_groups;
#if NQS_GENERATED_WORD_ECM
    _Atomic uint64_t generated_cofactors[5];
#endif
};

uint32_t nqs_pow32(uint32_t a, uint32_t b, uint32_t p);
uint32_t nqs_sqrt32(uint32_t n, uint32_t p);
uint64_t nqs_random(uint64_t *state);
int nqs_setup(nqs_context *ctx);
int nqs_poly_init(nqs_poly *poly, uint32_t count);
void nqs_poly_clear(nqs_poly *poly);
int nqs_poly_family(nqs_context *ctx, nqs_poly *poly, uint64_t family);
int nqs_poly_next(nqs_context *ctx, nqs_poly *poly);
int nqs_worker_next(nqs_worker *worker);
uint64_t nqs_clock(void);
#if NQS_PREPARATION_TIMINGS
void nqs_preparation_timing_report(void);
#endif
#if NQS_RECOVERY_TIMINGS
void nqs_recovery_timing_report(void);
#endif
void nqs_fail(nqs_context *ctx, const char *message);
int nqs_worker_init(nqs_worker *worker, nqs_context *ctx);
void nqs_worker_clear(nqs_worker *worker);
int nqs_sieve_polynomial(nqs_worker *worker);
int nqs_publish(nqs_worker *worker, nqs_candidate *candidate,
                 uint64_t lp1, uint64_t lp2);
int nqs_graph_init(nqs_context *ctx);
void nqs_graph_clear(nqs_context *ctx);
int nqs_postprocess(nqs_context *ctx);
int nqs_postprocess_dense(nqs_context *ctx);
int nqs_extract(nqs_context *ctx, const uint64_t *mask, uint32_t words);
int nqs_cached_matrix_eligible(const nqs_context *ctx);
int nqs_postprocess_cached(nqs_context *ctx);
int nqs_postprocess_lanczos(nqs_context *ctx);
int nqs_prime64(uint64_t n);
#if NQS_DLP_BASE2_REJECT
int nqs_dlp_base2_prp(uint64_t n);
#endif
uint32_t nqs_odd_inverse32(uint32_t odd);
uint64_t nqs_split64(uint64_t n, uint64_t *random, const _Atomic unsigned *stop);
uint64_t nqs_word_ecm(uint64_t n, const _Atomic unsigned *stop);
uint64_t nqs_split64_workspace(uint64_t n, uint64_t *random,
                                const _Atomic unsigned *stop,
                                nqs_ecm_workspace *workspace);
#endif
