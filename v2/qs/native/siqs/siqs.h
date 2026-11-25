#ifndef FACTOR_NATIVE_SIQS_H
#define FACTOR_NATIVE_SIQS_H
#include <stddef.h>
#include <stdint.h>

typedef struct nqs_context nqs_context;
/* Optional solver diagnostics, copied only before start or after completion.
 * Work counters retain the native solver's seven independent debit classes. */
typedef struct {
    uint64_t enabled, table4, runs, ineligible, fallbacks, checked;
    uint64_t peak_bytes, status, steps, packed_bytes, nnz;
    uint64_t proof[8], used[7];
    uint64_t register_ns, iterate_ns, extract_ns, cleanup_ns;
} nqs_lanczos_stats;
int nqs_debug_lanczos_stats(nqs_context *ctx, nqs_lanczos_stats *stats);
/* Finished owner after actual iteration: 0=bitwise,1=four-bit,4=eight-bit
 * lookup kernels. UINT32_MAX refuses missing/unstarted/noniterated owners. */
uint32_t nqs_debug_lanczos_kernel(nqs_context *ctx);
int nqs_debug_lanczos_stop(nqs_context *ctx, uint64_t polls);
/* Diagnostic native-owner parking after registration, before iteration.
 * Enable before start; release/cancel remains available while parked. */
int nqs_debug_hold_lanczos(nqs_context *ctx, uint32_t hold);
uint32_t nqs_debug_lanczos_ready(nqs_context *ctx);
/* Re-run the selected Lanczos solver against immutable finished-owner rows.
 * Returns1 same/2 alternate checked divisor, restoring the original factor.
 * Spent solver counters remain; supply a finite external controller. */
int nqs_debug_lanczos_replay(nqs_context *ctx);
/* Finished-owner original parity columns. The exact-size caller-owned buffer
 * has row_count columns of ceil((factor_base_size+1)/64) little-endian words. */
int nqs_debug_lanczos_rows(nqs_context *ctx, unsigned char *rows, size_t bytes);
typedef struct { uint32_t index, exponent; } nqs_factor;
typedef struct {
    uint32_t factor_base_size, blocks, large_prime_multiplier, threshold;
    uint32_t dlp_exponent100, small_prime_cutoff, threads, multiplier;
    uint32_t dlp_denominator, dlp_min_digits;
    uint32_t max_polynomials, max_relations, row_excess;
    uint64_t seed;
} nqs_config;
typedef struct {
    uint64_t families, polynomials, blocks, reports, relations, cycles;
    uint64_t full, slp, dlp, rejected, verification_failures;
    uint64_t positions, collection_ns, postprocess_ns;
    uint32_t multiplier, factor_base_size, pmax, threads, status;
    uint32_t workers_active, workers_parked;
} nqs_stats;

uint32_t nqs_abi(void);
nqs_context *nqs_create(const char *decimal_n, const nqs_config *config);
void nqs_destroy(nqs_context *ctx);
const char *nqs_error(const nqs_context *ctx);
uint32_t nqs_prime(const nqs_context *ctx, uint32_t index);
/* start creates a coordinator and a pthread team. wait only observes the
 * completion condition; cancellation is monotonic. destroy always joins.
 * Status: 0=created, 1=running, 2=factored, 3=exhausted, 4=cancelled, 5=failed.
 * No checkpoint/resume format is currently supported by this backend. */
int nqs_start(nqs_context *ctx);
int nqs_wait(nqs_context *ctx, uint32_t milliseconds);
void nqs_cancel(nqs_context *ctx);
void nqs_snapshot(nqs_context *ctx, nqs_stats *stats);
int nqs_result(nqs_context *ctx, char *factor, char *cofactor, size_t capacity);
/* 0=unresolved/composite, 1=probable prime, 2=proven prime (u64 MR domain). */
uint32_t nqs_certainty(nqs_context *ctx, uint32_t which);
int nqs_debug_stop_after_blocks(nqs_context *ctx, uint32_t blocks);
int nqs_debug_relation(nqs_context *ctx, uint32_t combined, uint32_t index,
                       char *u, char *square, size_t capacity,
                       nqs_factor *factors, uint32_t factor_capacity,
                       uint32_t *count, uint32_t *sign,
                       uint64_t *lp1, uint64_t *lp2);
int nqs_debug_prime64(uint64_t n);
/* Normalized exact cofactor operations: 0=multiply,1=add modulo n. Invalid
 * inputs leave result untouched. This invokes the production arithmetic. */
int nqs_debug_modular64(uint64_t a, uint64_t b, uint64_t n,
                        uint32_t operation, uint64_t *result);
/* Enable exhaustive FB checks on actual recovered reports before collection.
 * The four counters are checked reports, prime certificates, early prime
 * rejections and generic primality calls. Counters are diagnostic only. */
int nqs_debug_audit_recovery(nqs_context *ctx, uint32_t enabled);
int nqs_debug_recovery_counts(nqs_context *ctx, uint64_t *counts, size_t length);
/* Optional audit counts: examined small-credit reports, rejected reports and
 * reports retained on the dense/classic fallback, respectively. */
int nqs_debug_credit_counts(nqs_context *ctx, uint64_t *counts, size_t length);
int nqs_debug_stop_credit(nqs_context *ctx, uint32_t reports);
/* Unstarted global sparse fixture using the production small-credit filter;
 * NB1 and eligible wide NB2..NB4 owners are accepted. Other modes refuse.
 * Each array has 64 entries; values has 64 pairs of 192-byte remaining/u slots.
 * counts has 2 entries (raw,kept). Outputs must be disjoint. Returns 1 on
 * success, 2 on injected cancellation, 0 on refusal, without work charges. */
int nqs_debug_credit_batch(nqs_context *ctx, uint64_t family, uint32_t gray,
                            uint32_t *offsets, uint64_t *credits, uint32_t *kept,
                            char *values, size_t capacity, size_t value_length,
                            uint32_t *counts, size_t count_length);
/* With recovery auditing enabled, count actual global polynomials, sparse
 * batches, dense fallback blocks and retained classic blocks, in that order. */
int nqs_debug_flow_counts(nqs_context *ctx, uint64_t *counts, size_t length);
/* Actual candidate-oriented recovery groups, vector then scalar, with auditing
 * enabled. Stop injection counts these groups within one worker. */
int nqs_debug_resieve_counts(nqs_context *ctx, uint64_t *counts, size_t length);
int nqs_debug_registered_compression(uint32_t mask, uint32_t initial,
                                    const uint32_t *input, uint32_t *output,
                                    size_t length, uint32_t *count);
int nqs_debug_stop_resieve(nqs_context *ctx, uint32_t groups);
/* Private global sparse report, exact production recovery helper. Only the
 * small..medium FB range is removed; no publication or context work counters.
 * factors has96 slots, remaining has192 bytes, counts has 2 entries. */
int nqs_debug_report_resieve(nqs_context *ctx, uint64_t family, uint32_t gray,
                              uint32_t offset, nqs_factor *factors, size_t capacity,
                              uint32_t *count, char *remaining, size_t length,
                              uint64_t *counts, size_t count_length);
/* Same exact recovery fixture for an eligible wide NB2..NB4 owner and global
 * offsets below its interval width. Outputs are disjoint; other modes refuse. */
int nqs_debug_report_resieve_wide(nqs_context *ctx, uint64_t family, uint32_t gray,
                              uint32_t offset, nqs_factor *factors, size_t capacity,
                              uint32_t *count, char *remaining, size_t length,
                              uint64_t *counts, size_t count_length);
/* Unstarted-owner arithmetic fixture. Trial-test every integer through P to
 * establish the certificate's precondition for an arbitrary u64 input;
 * coprimality with the FB alone would be insufficient without Q provenance.
 * Returns -1 for invalid/nonreduced input, otherwise exact composite/prime. */
int nqs_debug_certified_prime(nqs_context *ctx, uint64_t value);
uint64_t nqs_debug_split64(nqs_context *ctx, uint64_t n, uint64_t seed);
uint32_t nqs_debug_mod32(nqs_context *ctx, uint32_t index, uint32_t value);
uint32_t nqs_debug_mod32_global(nqs_context *ctx, uint32_t index, uint32_t value);
/* Optional wide-build arithmetic fixture: FB primes below32768 and offsets
 * below max(131072,interval width). Returns UINT32_MAX outside that domain. */
uint32_t nqs_debug_mod32_wide(nqs_context *ctx, uint32_t index, uint32_t value);
/* Exact private three-word fixtures. Remainder accepts2<=p<2^32; export
 * requires three output u64 words, low first, GMP64 and0<=value<2^192.
 * Refusals leave outputs unchanged. The two-word fixtures retain their domain. */
int nqs_debug_word_remainder192(uint64_t low, uint64_t middle, uint64_t top,
                                 uint32_t p, uint32_t *result);
int nqs_debug_word_export192(const char *decimal, uint64_t *words, size_t length);
/* Exact u128 remainder for any u32 modulus >=2, using the production word
 * reducer. Export accepts nonnegative decimal integers through 2^128-1 on
 * 64-bit GMP limbs. Invalid inputs leave disjoint output slots untouched. */
int nqs_debug_word_remainder(uint64_t low, uint64_t high, uint32_t p,
                              uint32_t *result);
int nqs_debug_word_export(const char *decimal, uint64_t *low, uint64_t *high);
/* Enable a once-per-family path observer before start. force_gmp is 0 or 1;
 * refused when the optional word backend is absent. Counts are word/GMP. */
int nqs_debug_word_mode(nqs_context *ctx, uint32_t force_gmp);
int nqs_debug_word_counts(nqs_context *ctx, uint64_t *counts, size_t length);
/* Exactly 32768 writable bytes; roots are normalized and a repeated root
 * marks once. This invokes the same paired marker used by collection. */
int nqs_debug_mark_pair(uint8_t *sieve, uint32_t prime, uint32_t first,
                         uint32_t second, uint32_t weight);
/* Eight ordered 2..8191 progressions with normalized distinct root pairs.
 * Exactly 32768 score bytes and 128 disjoint sink bytes. Shared weight<=255.
 * Returns 2 for the production NEON helper, 1 for scalar, 0 without writes on
 * invalid input. Primes/roots have 8 u32 entries; score/sink storage must not
 * overlap each other or the input arrays. */
int nqs_debug_small_split(uint8_t *scores, size_t length,
                            uint8_t *sink, size_t sink_length,
                            const uint32_t *primes, const uint32_t *first,
                            const uint32_t *second, uint32_t weight);
/* Same exact paired progression contract, with steps through 32767. */
int nqs_debug_medium_split(uint8_t *scores, size_t length,
                            uint8_t *sink, size_t sink_length,
                            const uint32_t *primes, const uint32_t *first,
                            const uint32_t *second, uint32_t weight);
/* Bounded append fixture: input has four words, output has eight writable
 * words including store guards, capacity<=4. Rejection writes no hit words. */
int nqs_debug_compression(uint32_t mask, const uint32_t *input, uint32_t *output,
                            uint32_t capacity, uint32_t *count);
/* Four registered-width progressions, at most eight ordered global hits.
 * Output has12 words including store guards; returns2 NEON,1 scalar or4
 * when the optional NB1 proved-full first store actually executes. */
int nqs_debug_global_roots(const uint32_t *primes, const uint32_t *positions,
                            uint32_t *output, size_t length, uint32_t *count);
/* Optional wide-build counterpart: four progressions below131072, at most
 * sixteen ordered 17-bit hits plus four guards (length20). Input/output/count
 * must be disjoint. Refusals leave outputs untouched; returns2 NEON,1 scalar. */
int nqs_debug_wide_roots(const uint32_t *primes, const uint32_t *positions,
                            uint32_t *output, size_t length, uint32_t *count);
/* Actual compressed-root producer for widths4/6/8*32768. Four primes and
 * normalized roots (or width sentinels);36 output words, including4 guards.
 * Return0 refusal/no writes,1 scalar,2 executed bounded-two-hit body,
 * 3 other NEON body,4 executed full-first two-hit body. count records payload
 * words; outputs must be disjoint
 * from each other and both input arrays. Private admission only. */
int nqs_debug_bounded_wide_roots(const uint32_t *primes,
                                 const uint32_t *positions, uint32_t width,
                                 uint32_t *output, size_t length,
                                 uint32_t *count);
/* Private, unstarted worker; scores receives one full block without reports
 * or publication. Returns 1 plus the number of NEON groups actually marked,
 * zero on failure. This does not advance the computation's counters. */
int nqs_debug_sieve_block(nqs_context *ctx, uint64_t family, uint32_t gray,
                           uint32_t block, uint8_t *scores, size_t length);
/* The same private score oracle with actual executed medium/large counts.
 * Returns 1 for per-block hits,2 for a global hit representation. */
int nqs_debug_sieve_counts(nqs_context *ctx, uint64_t family, uint32_t gray,
                            uint32_t block, uint8_t *scores, size_t length,
                            uint32_t *medium_groups, uint32_t *large_vectors);
/* Additive diagnostic: actual private-sink group executions, including both
 * small and medium registrations. Other outputs keep their original meaning. */
int nqs_debug_sieve_split_counts(nqs_context *ctx, uint64_t family, uint32_t gray,
                            uint32_t block, uint8_t *scores, size_t length,
                            uint32_t *medium_groups, uint32_t *large_vectors,
                            uint32_t *split_groups);
/* Diagnostic only: keep finished workers alive for external stack sampling.
 * Enabling requires an unstarted owner. Releasing/cancelling wakes waiters. */
int nqs_debug_hold_workers(nqs_context *ctx, uint32_t hold);
/* Merge positive, strictly increasing factor lists. Returns the output count,
 * or -1 for invalid input, overflow, capacity or allocation refusal. Refusal
 * leaves output unchanged; empty inputs may have NULL pointers. */
int nqs_debug_short_cycle_merge(const nqs_factor *first, uint32_t first_count,
                                const nqs_factor *second, uint32_t second_count,
                                uint32_t base_count, nqs_factor *output,
                                uint32_t capacity);
/* Exact private inverse fixture: 2<=p<=2000000,0<a<p. Composite units
 * are allowed; invalid/nonunit input leaves result unchanged. */
int nqs_debug_euclid_inverse(uint32_t a, uint32_t p, uint32_t *result);
/* Debugging uses an unstarted context and a private polynomial owner.
 * Coefficients are decimal signed integers. roots has two canonical residues
 * per factor-base entry; UINT32_MAX means no root. */
int nqs_debug_polynomial(nqs_context *ctx, uint64_t family, uint32_t gray,
                         char *a, char *b, char *c, size_t capacity,
                         uint32_t *roots, size_t root_count);
/* The actual worker advance/prepare trajectory, without marking/publication.
 * Returned roots are canonical even when private storage is interval-relative.
 * indices has 20 slots in family order; counts has 2 slots: executed four-prime
 * root vectors and scalar large-prime updates. No context work is charged. */
int nqs_debug_worker_polynomial(nqs_context *ctx, uint64_t family, uint32_t gray,
                                char *a, char *b, char *c, size_t capacity,
                                uint32_t *roots, size_t root_count,
                                uint32_t *indices, size_t index_capacity,
                                uint32_t *factors, uint64_t *counts, size_t count_length);
/* Actual stored roots after a private worker trajectory. roots has2*FB entries,
 * relative hasFB disjoint bytes (1 for retained interval coordinates).
 * canonical=1 forces the full canonical fallback before preparation. No
 * context work/publication; the original polynomial oracle stays canonical. */
int nqs_debug_worker_coordinates(nqs_context *ctx, uint64_t family,
                                  uint32_t gray, uint32_t canonical,
                                  uint32_t *roots, size_t root_count,
                                  uint8_t *relative, size_t relative_count);
/* Finished-owner diagnostic counts from production workers; enabled only by
 * the exhaustive recovery audit before start. Same units as the fixture. */
int nqs_debug_root_counts(nqs_context *ctx, uint64_t *counts, size_t length);
/* Optional production inverse membership on four odd3..1023 moduli. Roots
 * are normalized or NQS_NONE, shifts normalized, offset<524288. Return1+mask,
 * forcing missing-root lanes to GMP fallback;0 refusal, no input writes. */
uint32_t nqs_debug_small_inverse(const uint32_t *primes, const uint32_t *first,
                                  const uint32_t *second, const uint32_t *shifts,
                                  uint32_t offset);
uint32_t nqs_debug_report_inverse(const uint32_t *primes, const uint32_t *first,
                                   const uint32_t *second, const uint32_t *shifts,
                                   uint32_t offset);
/* Actual optional four-query mask helper. All five arrays have four entries;
 * odd3..32767 moduli, normalized or missing roots, normalized shifts and
 * offsets<524288. Return1+four ordered nibbles,0 refusal/disabled; no writes. */
uint32_t nqs_debug_quad_report_masks(const uint32_t *primes,
    const uint32_t *first, const uint32_t *second, const uint32_t *shifts,
    const uint32_t *offsets);
/* Private group predicate: 0 refusal,1 no member,2 member. At most256 hits,
 * checked offsets and16..18-bit coordinates; no writes. */
/* Conservative sparse-hit prefilter:1=no hit,2=possible hit,0=refusal.
 * Four-word loads may include initialized following words, so slots must
 * cover count+3 words. Compare offsets are registered16..18-bit values. */
int nqs_debug_sparse_hit_filter(const uint32_t *hits, size_t count, size_t slots,
                                 const uint32_t *offsets, size_t reports,
                                 uint32_t bits);
/* Audited compiled eligibility and actual groups using offset comparisons. */
int nqs_debug_sparse_hit_counts(nqs_context *ctx, uint64_t *counts, size_t length);
int nqs_debug_group_hit_filter(const uint32_t *hits, size_t count,
                                const uint64_t *bitmap, size_t words,
                                uint32_t bits);
/* Finished audited owner: build selection, checked groups, skipped groups. */
int nqs_debug_hit_filter_counts(nqs_context *ctx, uint64_t *counts, size_t length);
/* Exact remaining weighted score, or UINT32_MAX for an unproved bound/input. */
uint32_t nqs_debug_score_budget(uint32_t bits, uint32_t min_log,
                                uint32_t threshold, uint32_t byte,
                                uint32_t removed);
/* Finished audited owner: selection,min-log,known,unknown,initial zero,
 * exhausted after hit,skipped tail groups,contradictions (must be zero). */
int nqs_debug_score_counts(nqs_context *ctx, uint64_t *counts, size_t length);
/* Private carried-root/score fixture, at most4 family/Gray trajectories and16
 * block visits per trajectory, with one retained worker. Scores have32768bytes
 * per visit; roots have2*FB u32 values per visit, NQS_NONE for untracked groups.
 * Roots describe the next block. Counts: split groups, actual carried loads.
 * Restores score tiles between visits, leaving root/sequence state intact.
 * Disjoint buffers, unstarted owner only; no publication or paid work. */
int nqs_debug_carried_blocks(nqs_context *ctx, const uint64_t *families,
                              const uint32_t *grays, size_t trajectories,
                              const uint32_t *blocks, size_t steps,
                              uint32_t *roots, size_t root_length,
                              uint8_t *scores, size_t score_length,
                              uint64_t *counts, size_t count_length);
/* Odd2^32<n<2^63 only. Seven values: R,R²,-inverse,encoded a/b/product,
 * decoded product, all modulo n except the inverse modulo2^64. */
int nqs_debug_montgomery64(uint64_t a, uint64_t b, uint64_t n,
                            uint64_t *values, size_t length);
/* Canonical/production rho: factor pair, final PRNG pair, step-count pair,
 * actual Montgomery eligibility. A set stop is observed at the usual site. */
int nqs_debug_split_equivalence(uint64_t n, uint64_t seed, uint32_t stopped,
                                uint64_t *values, size_t length);
/* Fixed-curve diagnostic: divisor, curves, stage1, stage2, polls, stopped,
 * eligible. The optional stop index injects cancellation at a logical poll. */
int nqs_debug_word_ecm(uint64_t n, uint32_t stop_after,
                       uint64_t *values, size_t length);
/* Canonical input X/Z, s, B1, stage1 X/Z, stage2 accumulator, R mod n,
 * setup gcd (zero when setup succeeds). */
int nqs_debug_word_ecm_curve(uint64_t n, uint32_t curve,
                             uint64_t *values, size_t length);
int nqs_debug_word_ecm_product(uint64_t a, uint64_t b, uint64_t n,
                               uint64_t *value);
int nqs_debug_split_selected(uint64_t n, uint64_t seed, uint32_t stopped,
                              uint64_t *values, size_t length);
/* Generated executor: factor, curves, units, pairs, gcds, polls, stopped,
 * eligible, recovery replays, reserved. No Python callbacks are used. */
int nqs_debug_generated_ecm(uint64_t n, uint32_t curves, uint32_t stop_after,
                            uint64_t *values, size_t length);
int nqs_debug_generated_multiply(uint64_t n, uint64_t x, uint64_t z,
                                  uint64_t a24, uint32_t scalar,
                                  uint64_t *values, size_t length);
int nqs_debug_generated_product(uint64_t a, uint64_t b, uint64_t n,
                                 uint64_t *value);
int nqs_debug_generated_babies(uint64_t n, uint64_t x, uint64_t z, uint64_t a24,
                                uint32_t stop_after, uint64_t *values, size_t length);
int nqs_debug_generated_cross(uint64_t n, uint64_t gx, uint64_t gz,
                               uint64_t bx, uint64_t bz, uint64_t *value);
/* Input X/Z,a24,B1/B2,stage1 X/Z,gcd,setup outcome,sigma,R,
 * selected center X/Z and eight baby X/Z pairs, all canonical. */
/* Exact setup only: x,z,a24,factor,accepted,unit-certificate-used,GCD calls.
 * A refused/retry setup has accepted=0; a proper factor is reported separately. */
int nqs_debug_generated_setup(uint64_t n, uint32_t curve,
                               uint64_t *values, size_t length);
int nqs_debug_generated_curve(uint64_t n, uint32_t curve, uint32_t center,
                              uint64_t *values, size_t length);
int nqs_debug_generated_split64(uint64_t n, uint64_t seed, uint32_t stopped,
                                uint64_t *values, size_t length);
int nqs_debug_generated_batch(uint64_t n, const uint64_t *terms, size_t count,
                              uint32_t stop_after, uint64_t *values, size_t length);
/* Completed worker totals: calls, eligible, word factors, rho fallbacks,
 * cancellations, fixed scratch bytes per worker. Off builds report zeros. */
int nqs_debug_generated_counts(nqs_context *ctx, uint64_t *values, size_t length);
/* Private identity-provenance elimination, rows/masks disjoint writablearrays.
 * Returns0 refusal,2 deterministic stop,3 complete. Metadata allocations -1
 * unlimited,0/1 inject failure,2 admit both. No resume state is retained. */
int nqs_debug_cached_matrix(uint32_t count, uint32_t columns,
                             uint64_t *rows, size_t row_words,
                             uint64_t *masks, size_t mask_words,
                             uint64_t limit, int32_t allocations, uint64_t *xors);
/* Finished-owner build selection, actual cached runs and cached XOR count. */
int nqs_debug_matrix_counts(nqs_context *ctx, uint64_t *counts, size_t length);
/* Finished successful owner only; fresh scratch, original factor restored,
 * diagnostic counts retained. 1=exact same first factor; optional Lanczos
 * builds also return2 for an independently checked alternate proper divisor.
 * Caller supplies a finite external controller; production stays asynchronous. */
int nqs_debug_postprocess_replay(nqs_context *ctx, uint32_t cached);
#endif
