#include "internal.h"
#include <stdlib.h>
#include <string.h>
#if NQS_NB1_FULL_TRACE
#include <stdio.h>
#endif
#if NQS_RECOVERY_TIMINGS
#include <inttypes.h>
#include <stdio.h>
typedef struct {
    uint64_t scan_ns, phases[3], last, calls, scans, interrupted;
    uint32_t phase;
} nqs_recovery_timing;
static _Thread_local nqs_recovery_timing recovery_timing;

static void recovery_checkpoint(uint32_t next) {
    uint64_t now = nqs_clock();
    if (now >= recovery_timing.last)
        recovery_timing.phases[recovery_timing.phase] += now - recovery_timing.last;
    recovery_timing.last = now;
    recovery_timing.phase = next;
}

void nqs_recovery_timing_report(void) {
    fprintf(stderr, "NQS_RECOVERY_TIMINGS {\"scan_ns\":%" PRIu64
            ",\"valuation_ns\":%" PRIu64 ",\"large_ns\":%" PRIu64
            ",\"finish_ns\":%" PRIu64 ",\"calls\":%" PRIu64
            ",\"scans\":%" PRIu64 ",\"interrupted\":%" PRIu64 "}\n",
            recovery_timing.scan_ns, recovery_timing.phases[0],
            recovery_timing.phases[1], recovery_timing.phases[2],
            recovery_timing.calls, recovery_timing.scans,
            recovery_timing.interrupted);
}
#endif
#if NQS_PREPARATION_TIMINGS
#include <inttypes.h>
#include <stdio.h>
static _Thread_local uint64_t preparation_root_ns, preparation_paint_ns;
static _Thread_local uint64_t preparation_calls, preparation_aborts;

void nqs_preparation_timing_report(void) {
    /* Explicit diagnostic builds only. Worker-local accumulation avoids
     * contention and owner-layout changes; each worker reports at exit. */
    fprintf(stderr, "NQS_PREPARATION_TIMINGS {\"root_ns\":%" PRIu64
            ",\"paint_ns\":%" PRIu64 ",\"calls\":%" PRIu64
            ",\"aborts\":%" PRIu64 "}\n", preparation_root_ns,
            preparation_paint_ns, preparation_calls, preparation_aborts);
}
#endif
#if NQS_NEON
#include <arm_neon.h>
static pthread_once_t compression_once = PTHREAD_ONCE_INIT;
static uint8_t compression_masks[16][16];

static void initialize_compression(void) {
    for (uint32_t mask = 0; mask < 16; ++mask) {
        memset(compression_masks[mask], 255, 16);
        uint32_t next = 0;
        for (uint32_t lane = 0; lane < 4; ++lane)
            if (mask & (1U << lane)) {
                for (uint32_t byte = 0; byte < 4; ++byte)
                    compression_masks[mask][4 * next + byte] = (uint8_t)(4 * lane + byte);
                ++next;
            }
    }
}
#endif

#if NQS_REPORT_INVERSE_TRACE
#include <stdio.h>
static _Thread_local int report_inverse_traced;
#endif
#if NQS_BATCHED_RESIEVE_TRACE
#include <stdio.h>
static _Thread_local uint32_t batch_resieve_traced;
#endif
#if NQS_COMPACT_QUERY_TRACE
#include <stdio.h>
static _Thread_local int compact_query_traced;
#endif

#include "presieve.h"

int nqs_worker_init(nqs_worker *w, nqs_context *ctx) {
    memset(w, 0, sizeof(*w));
    w->ctx = ctx;
    if (NQS_SMALL_CREDIT) w->valid_reports = UINT64_MAX;
    mpz_inits(w->value, w->check, w->power, w->product, NULL);
    int ok = nqs_poly_init(&w->poly, ctx->base.count);
    size_t width = (size_t)2 * ctx->config.blocks * NQS_BLOCK;
    w->interval = malloc(width + 1);
    if (w->interval) w->interval[width] = 0;
    w->sieve = w->interval;
    _Static_assert(NQS_BLOCK <= UINT16_MAX, "candidate IDs must fit u16");
    _Static_assert(2 * NQS_BLOCK == UINT16_MAX + 1U, "legacy global offsets must fit u16");
    _Static_assert(4 * NQS_BLOCK == 1U << 17, "wide offsets must fit 17 bits");
    _Static_assert(8 * NQS_BLOCK == 1U << 18, "larger offsets must fit 18 bits");
    _Static_assert(((15U << 18) | ((1U << 18) - 1)) < (1U << 24),
                   "wide offsets and lane tags must not overlap weights");
    uint32_t wide = NQS_WIDE_DIRECT && ctx->config.blocks >= 2
                    && ctx->config.blocks <= 4
                    && ctx->base.large_groups && !ctx->debug_stop_blocks;
    w->direct_groups = ctx->base.large_groups;
    if (ctx->config.blocks != 1 && !wide) w->direct_groups = 0;
    w->global_hits = (ctx->config.blocks == 1 || wide) && !ctx->debug_stop_blocks;
    w->interval_width = (uint32_t)width;
    w->offset_bits = wide ? 17 + (ctx->config.blocks > 2) : 16;
    w->offset_mask = (1U << w->offset_bits) - 1;
    uint32_t lists = w->global_hits ? 1 : 2 * ctx->config.blocks;
    if (!w->global_hits) w->report_ids = malloc(NQS_BLOCK * sizeof(uint16_t));
    w->report_bits = malloc((w->global_hits ? width : NQS_BLOCK) / 8);
    /* A large prime has at most one hit per root per block. Global lists
     * reserve both roots across the whole interval; dense IDs are lazy. */
    w->hit_capacity = (w->global_hits ? 4 * ctx->config.blocks : 2) * ctx->base.count;
    w->hit_stride = w->hit_capacity + (w->direct_groups ? 4 : 0);
    w->hits = malloc((size_t)lists * w->hit_stride * sizeof(nqs_hit));
    if (w->direct_groups) {
        w->group_ends = malloc((size_t)lists * w->direct_groups * sizeof(uint32_t));
#if NQS_NEON
        if (pthread_once(&compression_once, initialize_compression)) return 0;
#endif
    }
    if (NQS_CARRIED_MEDIUM && NQS_NEON && w->global_hits
        && ctx->config.blocks >= 2 && (NQS_SMALL_SPLIT_SINK || NQS_MEDIUM_SPLIT_SINK))
        w->medium_roots = malloc((size_t)2 * ctx->base.medium * sizeof(uint16_t));
    w->random = ctx->config.seed;
    return ok && w->interval && (w->global_hits || w->report_ids) && w->report_bits && w->hits
           && (!w->direct_groups || w->group_ends)
           && (!(NQS_CARRIED_MEDIUM && NQS_NEON && w->global_hits
                 && ctx->config.blocks >= 2
                 && (NQS_SMALL_SPLIT_SINK || NQS_MEDIUM_SPLIT_SINK)) || w->medium_roots);
}

void nqs_worker_clear(nqs_worker *w) {
#if NQS_GENERATED_WORD_ECM
    for (unsigned j = 0; j < 5; ++j) {
        atomic_fetch_add_explicit(w->ctx->generated_cofactors + j,
            w->cofactor_workspace.totals[j], memory_order_relaxed);
        w->cofactor_workspace.totals[j] = 0;
    }
#endif
    for (uint32_t i = 0; i < w->candidate_initialized; ++i)
        mpz_clears(w->candidates[i].remaining, w->candidates[i].u, NULL);
    free(w->candidates); free(w->hits); free(w->interval); free(w->report_ids);
    free(w->report_bits);
    free(w->group_ends);
    if (NQS_CARRIED_MEDIUM) free(w->medium_roots);
    nqs_poly_clear(&w->poly);
    mpz_clears(w->value, w->check, w->power, w->product, NULL);
}

static int factor(nqs_worker *w, nqs_candidate *c, uint32_t i, uint32_t exponent) {
    if (!exponent) return 1;
    for (uint32_t j = 0; j < c->count; ++j)
        if (c->factors[j].index == i) {
            c->factors[j].exponent += exponent;
            return 1;
        }
    if (c->count == NQS_MAX_FACTORS) {
        nqs_fail(w->ctx, "candidate factor capacity exceeded");
        return 0;
    }
    c->factors[c->count++] = (nqs_factor){i, exponent};
    return 1;
}

static int divide(nqs_worker *w, nqs_candidate *c, uint32_t i) {
    uint32_t p = w->ctx->base.prime[i], exponent = 0;
    while (mpz_divisible_ui_p(c->remaining, p)) {
        mpz_divexact_ui(c->remaining, c->remaining, p);
        ++exponent;
    }
    return factor(w, c, i, exponent);
}

static int report_kept(const nqs_worker *w, uint32_t index) {
    /* Only global sparse mode uses this mask, and it admits at most 64
     * reports. Other modes short-circuit before the shift. */
    return !NQS_SMALL_CREDIT || !w->global_hits || !w->sparse
           || ((w->valid_reports >> index) & 1);
}

static uint64_t small_credit(nqs_worker *w, nqs_candidate *c) {
    nqs_base *base = &w->ctx->base;
    /* Report bytes 128..255 and T<=127 give base credit<=255. Each of at
     * most 96 records has u32 exponent and u8 weight, so the sum is<2^47. */
    uint64_t credit = 256U - w->interval[c->offset] + w->ctx->config.threshold;
    for (uint32_t k = 0; k < c->count; ++k) {
        nqs_factor item = c->factors[k];
        if (item.index < base->small || item.index == 0) {
            credit += (uint64_t)item.exponent * base->logp[item.index];
#if NQS_PRESIEVE_STORE_BYTES
            /* The full valuation above includes the initializer's complete
             * capped contribution, so subtract it without double credit. */
            credit -= presieved_weight(base->prime[item.index],
                                         w->ctx->config.small_prime_cutoff,
                                         item.exponent);
#endif
        }
    }
    return credit;
}

static int filter_small_credit(nqs_worker *w, int record) {
    nqs_context *ctx = w->ctx;
    if (!NQS_SMALL_CREDIT || !w->global_hits || !w->sparse) return 1;
    if (w->candidate_count > NQS_SPARSE_REPORTS) return 0;
    uint32_t checked = 0, rejected = 0;
    int result = 1;
    for (uint32_t j = 0; j < w->candidate_count; ++j) {
        if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
            || atomic_load_explicit(&ctx->collection_done, memory_order_relaxed)) {
            result = 2;
            break;
        }
        nqs_candidate *c = w->candidates + j;
        if (small_credit(w, c) < ctx->config.threshold + NQS_SMALL_CREDIT) {
            /* Objects and their GMP owners remain in place. Clearing both
             * views excludes this report from direct hits and later stages. */
            w->valid_reports &= ~(UINT64_C(1) << j);
            w->report_bits[c->offset >> 6] &= ~(UINT64_C(1) << (c->offset & 63));
            ++rejected;
        }
        ++checked;
        if (ctx->debug_stop_credit && checked >= ctx->debug_stop_credit) {
            atomic_store_explicit(&ctx->stop, 1, memory_order_relaxed);
            result = 2;
            break;
        }
    }
    if (record) {
        atomic_fetch_add_explicit(&ctx->counts.rejected, rejected, memory_order_relaxed);
        if (ctx->debug_audit_recovery) {
            atomic_fetch_add_explicit(&ctx->credit_checked, checked, memory_order_relaxed);
            atomic_fetch_add_explicit(&ctx->credit_rejected, rejected, memory_order_relaxed);
        }
    }
    return result;
}

static void candidate_u(nqs_worker *w, nqs_candidate *c, uint32_t block) {
    /* Sparse offsets span the full interval; dense offsets are block-local.
     * With at most eight blocks per side every signed intermediate fits i32. */
    int32_t x = (int32_t)c->offset - (int32_t)(w->ctx->config.blocks * NQS_BLOCK);
    if (!w->sparse) x += (int32_t)(block * NQS_BLOCK);
    mpz_mul_si(c->u, w->poly.a, x);
    if (w->poly.q2) mpz_mul_2exp(c->u, c->u, 1);
    mpz_add(c->u, c->u, w->poly.b);
}

static int candidate(nqs_worker *w, uint32_t offset, int32_t x) {
    uint32_t i = w->candidate_count;
    if (i == w->candidate_capacity) {
        uint32_t capacity = w->candidate_capacity ? 2 * w->candidate_capacity : 64;
        if (capacity > NQS_BLOCK) return 0;
        void *p = realloc(w->candidates, (size_t)capacity * sizeof(nqs_candidate));
        if (!p) return 0;
        w->candidates = p;
        w->candidate_capacity = capacity;
    }
    if (i == w->candidate_initialized) {
        mpz_init2(w->candidates[i].remaining, 384);
        mpz_init2(w->candidates[i].u, 384);
        ++w->candidate_initialized;
    }
    nqs_candidate *c = w->candidates + i;
    c->count = 0; c->offset = offset;
    /* C is validated on every Gray step. Horner evaluation avoids a square
     * and exact division per report; U is needed only at publication/export. */
    mpz_mul_si(c->remaining, w->poly.a, x);
    mpz_add(c->remaining, c->remaining, w->poly.b);
    if (!w->poly.q2) mpz_add(c->remaining, c->remaining, w->poly.b);
    mpz_mul_si(c->remaining, c->remaining, x);
    mpz_add(c->remaining, c->remaining, w->poly.c);
    if (!mpz_sgn(c->remaining)) return 1;
    c->sign = mpz_sgn(c->remaining) < 0;
    mpz_abs(c->remaining, c->remaining);
    if (NQS_SCORE_EXIT && w->global_hits && w->sparse && w->direct_groups
        && w->ctx->base.score_min_log) {
        size_t bits = mpz_sizeinbase(c->remaining, 2);
        c->norm_bits = bits <= 255 ? (uint32_t)bits : 256;
    }
    if (!w->sparse) w->report_ids[offset] = (uint16_t)i;
    uint32_t position = offset + w->report_origin;
    w->report_bits[position >> 6] |= UINT64_C(1) << (position & 63);
    ++w->candidate_count;
    return 1;
}

static int scan(nqs_worker *w, uint32_t block) {
    w->candidate_count = 0;
    w->sparse = 0;
    if (NQS_SMALL_CREDIT) w->valid_reports = UINT64_MAX;
    w->report_origin = w->global_hits ? block * NQS_BLOCK : 0;
    if (!w->report_ids) {
        w->report_ids = malloc(NQS_BLOCK * sizeof(uint16_t));
        if (!w->report_ids) return 0;
    }
    /* Global hits retain their full positions even during a dense block's
     * fallback. Clear the whole interval so stale membership from another
     * block cannot select a reused local ID. Dense IDs are bounded by32768. */
    memset(w->report_bits, 0, (w->global_hits ? w->interval_width : NQS_BLOCK) / 8);
    int32_t start = (int32_t)(block * NQS_BLOCK)
                  - (int32_t)(w->ctx->config.blocks * NQS_BLOCK);
    for (uint32_t i = 0; i < NQS_BLOCK; i += 16) {
#if NQS_NEON
        uint8x16_t bytes = vld1q_u8(w->sieve + i);
        if (!(vmaxvq_u8(bytes) & 128)) continue;
#endif
        for (uint32_t j = 0; j < 16; ++j)
            if (w->sieve[i + j] & 128)
                if (!candidate(w, i + j, start + (int32_t)i + (int32_t)j)) return 0;
    }
    atomic_fetch_add_explicit(&w->ctx->counts.reports, w->candidate_count, memory_order_relaxed);
    return 1;
}

#if NQS_WIDE_SPARSE_SCAN && NQS_NEON
_Static_assert((2 * NQS_BLOCK) % 128 == 0,
               "registered score intervals must contain whole scan tiles");
#ifndef NQS_SPARSE_SCAN_STOPPED
#define NQS_SPARSE_SCAN_STOPPED(ctx, offset) \
    (atomic_load_explicit(&(ctx)->stop, memory_order_relaxed) \
     || atomic_load_explicit(&(ctx)->collection_done, memory_order_relaxed))
#endif

/* Return the ordered report count, -1 for dense output, or -2 for a stop. */
static inline __attribute__((always_inline)) int collect_sparse_offsets(
    nqs_worker *w) {
    uint32_t reports = 0;
    for (uint32_t i = 0; i < w->interval_width; i += 128) {
        /* Keep the original logical stop sites. A fixture can inject flags
         * through this predicate without changing the production observer. */
        if (!(i & 255) && NQS_SPARSE_SCAN_STOPPED(w->ctx, i)) return -2;
        const uint8_t *scores = w->interval + i;
        uint8x16_t a = vorrq_u8(vld1q_u8(scores), vld1q_u8(scores + 16));
        uint8x16_t b = vorrq_u8(vld1q_u8(scores + 32), vld1q_u8(scores + 48));
        uint8x16_t c = vorrq_u8(vld1q_u8(scores + 64), vld1q_u8(scores + 80));
        uint8x16_t d = vorrq_u8(vld1q_u8(scores + 96), vld1q_u8(scores + 112));
        uint8x16_t combined = vorrq_u8(vorrq_u8(a, b), vorrq_u8(c, d));
        /* OR preserves whether any byte has its high bit set. Every load
         * lies inside a registered interval, including dense early exits.
         * Positive tiles retain the original 16-byte/byte discovery order. */
        if (!(vmaxvq_u8(combined) & 128)) continue;
        for (uint32_t part = 0; part < 128; part += 16) {
            if (!(vmaxvq_u8(vld1q_u8(scores + part)) & 128)) continue;
            for (uint32_t j = 0; j < 16; ++j) {
                if (!(scores[part + j] & 128)) continue;
                if (reports == NQS_SPARSE_REPORTS) return -1;
                w->sparse_offsets[reports++] = i + part + j;
            }
        }
    }
    return (int)reports;
}
#endif

static int scan_sparse(nqs_worker *w, int record) {
    uint32_t reports = 0;
#if NQS_WIDE_SPARSE_SCAN && NQS_NEON
    int collected = collect_sparse_offsets(w);
    if (collected == -2) return 2;
    if (collected == -1) return 0;
    reports = (uint32_t)collected;
#else
    for (uint32_t i = 0; i < w->interval_width; i += 16) {
        if (!(i & 255) && (atomic_load_explicit(&w->ctx->stop, memory_order_relaxed)
            || atomic_load_explicit(&w->ctx->collection_done, memory_order_relaxed))) return 2;
#if NQS_NEON
        if (!(vmaxvq_u8(vld1q_u8(w->interval + i)) & 128)) continue;
#endif
        for (uint32_t j = 0; j < 16; ++j) {
            if (!(w->interval[i + j] & 128)) continue;
            if (reports == NQS_SPARSE_REPORTS) return 0;
            w->sparse_offsets[reports++] = i + j;
        }
    }
#endif
    w->candidate_count = 0;
    w->sparse = 1;
    if (NQS_SMALL_CREDIT) w->valid_reports = UINT64_MAX;
    w->report_origin = 0;
    /* A previous dense block may leave local IDs and upper bitmap words.
     * Sparse mode clears the entire global membership and never uses IDs. */
    memset(w->report_bits, 0, w->interval_width / 8);
    for (uint32_t j = 0; j < reports; ++j) {
        uint32_t offset = w->sparse_offsets[j];
        int32_t x = (int32_t)offset - (int32_t)(w->ctx->config.blocks * NQS_BLOCK);
        if (!candidate(w, offset, x)) return -1;
    }
    if (record)
        atomic_fetch_add_explicit(&w->ctx->counts.reports, w->candidate_count, memory_order_relaxed);
    return 1;
}

static uint32_t report_index(nqs_worker *w, uint32_t offset) {
    if (!(w->report_bits[offset >> 6] & (UINT64_C(1) << (offset & 63))))
        return NQS_NONE;
    if (!w->sparse) return w->report_ids[offset & (NQS_BLOCK - 1)];
    uint32_t low = 0, high = w->candidate_count;
    while (low < high) {
        uint32_t middle = low + (high - low) / 2;
        if (w->candidates[middle].offset < offset) low = middle + 1;
        else high = middle;
    }
    return low < w->candidate_count && w->candidates[low].offset == offset ? low : NQS_NONE;
}

#if NQS_LARGE_RECOVERY_QUEUE && NQS_NEON && !NQS_GROUP_HIT_FILTER
#include "large_recovery.h"
#endif

static int group_has_report(const nqs_hit *hits, uint32_t count,
                            const uint64_t *bitmap, uint32_t mask) {
    uint64_t any = 0;
    /* Independent bitmap reads avoid a branch for every non-survivor. Only
     * bit zero matters: higher bits describe other positions in the word. */
#if defined(__clang__)
#pragma clang loop unroll_count(4)
#endif
    for (uint32_t j = 0; j < count; ++j) {
        uint32_t offset = hits[j] & mask;
        any |= bitmap[offset >> 6] >> (offset & 63);
    }
    return (int)(any & 1);
}

#if NQS_NEON
static inline __attribute__((always_inline)) int group_matches_offsets(
    const nqs_hit *hits, uint32_t count, const uint32_t *offsets, uint32_t mask) {
    uint32x4_t a = vdupq_n_u32(offsets[0]), b = vdupq_n_u32(offsets[1]);
    uint32x4_t c = vdupq_n_u32(offsets[2]), d = vdupq_n_u32(offsets[3]);
    uint32x4_t positions = vdupq_n_u32(mask), any = vdupq_n_u32(0);
    /* All four loaded words are initialized. Following-group/guard matches
     * may keep an extra group; the original hit loop checks actual members. */
    for (uint32_t j = 0; j < count; j += 4) {
        uint32x4_t value = vandq_u32(vld1q_u32(hits + j), positions);
        uint32x4_t first = vorrq_u32(vceqq_u32(value, a), vceqq_u32(value, b));
        uint32x4_t second = vorrq_u32(vceqq_u32(value, c), vceqq_u32(value, d));
        any = vorrq_u32(any, vorrq_u32(first, second));
    }
    return vmaxvq_u32(any) != 0;
}
#endif

int nqs_debug_sparse_hit_filter(const uint32_t *hits, size_t count, size_t slots,
                                 const uint32_t *offsets, size_t reports,
                                 uint32_t bits) {
    if (!hits || !offsets || count > 256 || slots < count + 3 || slots > 260
        || reports > 4 || bits < 16 || bits > 18) return 0;
    uint32_t selected[4] = {NQS_NONE, NQS_NONE, NQS_NONE, NQS_NONE};
    uint32_t mask = (1U << bits) - 1;
    for (size_t i = 0; i < reports; ++i) {
        if (offsets[i] > mask) return 0;
        selected[i] = offsets[i];
    }
#if NQS_NEON
    return 1 + group_matches_offsets(hits, (uint32_t)count, selected, mask);
#else
    for (size_t j = 0; j < ((count + 3) & ~(size_t)3); ++j)
        for (size_t i = 0; i < 4; ++i)
            if ((hits[j] & mask) == selected[i]) return 2;
    return 1;
#endif
}

int nqs_debug_sparse_hit_counts(nqs_context *ctx, uint64_t *counts, size_t length) {
    if (!ctx || !counts || length != 2 || !ctx->debug_audit_recovery
        || !atomic_load_explicit(&ctx->finished, memory_order_acquire)) return 0;
    counts[0] = NQS_SPARSE_HIT_COMPARE && NQS_NEON && NQS_GROUP_HIT_FILTER;
    counts[1] = atomic_load_explicit(&ctx->compared_hit_groups, memory_order_relaxed);
    return 1;
}

int nqs_debug_group_hit_filter(const uint32_t *hits, size_t count,
                                const uint64_t *bitmap, size_t words,
                                uint32_t bits) {
    if (!hits || !bitmap || count > 256 || bits < 16 || bits > 18
        || !words || words > (1U << bits) / 64) return 0;
    uint32_t mask = (1U << bits) - 1;
    for (size_t j = 0; j < count; ++j)
        if ((hits[j] & mask) >= words * 64) return 0;
    return 1 + group_has_report(hits, (uint32_t)count, bitmap, mask);
}

int nqs_debug_hit_filter_counts(nqs_context *ctx, uint64_t *counts, size_t length) {
    if (!ctx || !counts || length != 3 || !ctx->debug_audit_recovery
        || !atomic_load_explicit(&ctx->finished, memory_order_acquire)) return 0;
    counts[0] = NQS_GROUP_HIT_FILTER;
    counts[1] = atomic_load_explicit(&ctx->hit_groups_checked, memory_order_relaxed);
    counts[2] = atomic_load_explicit(&ctx->hit_groups_skipped, memory_order_relaxed);
    return 1;
}

static uint32_t score_budget(uint32_t bits, uint32_t min_log,
                              uint32_t threshold, uint32_t byte,
                              uint32_t removed) {
    if (!bits || bits > 255 || !min_log || min_log > 31
        || threshold > 127 || byte > 255 || removed > 255
        || bits + (bits - 1) / min_log > 256) return NQS_NONE;
    uint32_t score = (threshold + 256 - byte) & 255;
    return removed <= score ? score - removed : NQS_NONE;
}

uint32_t nqs_debug_score_budget(uint32_t bits, uint32_t min_log,
                                uint32_t threshold, uint32_t byte,
                                uint32_t removed) {
    return score_budget(bits, min_log, threshold, byte, removed);
}

int nqs_debug_score_counts(nqs_context *ctx, uint64_t *counts, size_t length) {
    if (!ctx || !counts || length != 8 || !ctx->debug_audit_recovery
        || !atomic_load_explicit(&ctx->finished, memory_order_acquire)) return 0;
    counts[0] = NQS_SCORE_EXIT; counts[1] = ctx->base.score_min_log;
    for (uint32_t i = 0; i < 6; ++i)
        counts[i + 2] = atomic_load_explicit(&ctx->score_counts[i], memory_order_relaxed);
    return 1;
}

static uint32_t prepare_large_scores(nqs_worker *w) {
    nqs_base *base = &w->ctx->base;
    uint32_t active = 0;
    for (uint32_t j = 0; j < w->candidate_count; ++j) {
        if (!report_kept(w, j)) continue;
        nqs_candidate *c = w->candidates + j;
        uint32_t removed = 0;
#if NQS_PRESIEVE_STORE_BYTES
        uint32_t presieved = 0;
#endif
        for (uint32_t k = 0; k < c->count; ++k) {
            uint32_t i = c->factors[k].index;
            if (i >= base->small && i < base->medium && w->poly.root1[i] != NQS_NONE)
                removed += base->logp[i];
#if NQS_PRESIEVE_STORE_BYTES
            presieved += presieved_weight(base->prime[i],
                                           w->ctx->config.small_prime_cutoff,
                                           c->factors[k].exponent);
#endif
        }
        /* Each distinct sieved divisor p>=2^L contributes w<=log2(p)+1.
         * For a b-bit norm, k<=floor((b-1)/L), hence S<b+k. The checked
         * bound makes S<256, so the byte determines the exact total score.
         * Count each recovered prime once, regardless of its multiplicity;
         * rootless A-primes and unsieved small primes contributed no score. */
        uint32_t byte = w->interval[c->offset];
#if NQS_PRESIEVE_STORE_BYTES
        /* Small recovery has removed2 and unsieved3 completely. Undo their
         * exact initializer credit modulo256 before applying the
         * unchanged S<256 proof for primes>=base.small. Unsieved small
         * primes must never participate in that minimum-prime bound. */
        byte = (byte + presieved) & 255U;
#endif
        uint32_t score = score_budget(c->norm_bits, base->score_min_log,
                                      w->ctx->config.threshold, byte, removed);
        w->remaining_scores[j] = score == NQS_NONE ? UINT16_MAX : (uint16_t)score;
        ++w->score_counts[score == NQS_NONE ? 1 : 0];
        if (score == 0) {
            w->report_bits[c->offset >> 6] &= ~(UINT64_C(1) << (c->offset & 63));
            ++w->score_counts[2];
        } else ++active;
    }
    return active;
}

static uint32_t first_root(nqs_worker *w, uint32_t i, unsigned second, uint32_t block) {
    uint32_t p = w->ctx->base.prime[i];
    uint32_t root = second ? w->poly.root2[i] : w->poly.root1[i];
    /* Geometry is immutable. Its Euclidean coordinate shifts are registered
     * once, rather than dividing by p again in every mark/resieve/root pass.
     * Both operands are <p; u64 addition proves the width even if the prime
     * envelope later grows, and one subtraction normalizes the result. */
    uint32_t shift = w->ctx->base.block_shift[(size_t)block * w->ctx->base.count + i];
    uint64_t value = (uint64_t)root + shift;
    return (uint32_t)(value >= p ? value - p : value);
}

static void advance_large_scalar(nqs_worker *w, uint32_t i) {
    if (!w->poly.large_pending) return;
    uint32_t p = w->ctx->base.prime[i];
    uint32_t changed = w->poly.large_pending - 1;
    uint32_t d = w->poly.increments[(size_t)changed * w->ctx->base.count + i];
    if (!w->poly.large_subtract && d) d = p - d;
    uint64_t r1 = (uint64_t)w->poly.root1[i] + d;
    uint64_t r2 = (uint64_t)w->poly.root2[i] + d;
    w->poly.root1[i] = (uint32_t)(r1 >= p ? r1 - p : r1);
    w->poly.root2[i] = (uint32_t)(r2 >= p ? r2 - p : r2);
    ++w->root_scalar;
}

static uint32_t small_mod(uint32_t value, uint32_t prime, uint32_t reciprocal) {
    /* value<65536 and prime<32768 imply value*prime<2^31<2^32.
     * With reciprocal=ceil(2^32/prime), reciprocal error contributes less
     * than 1/prime to value/prime, so the integer quotient is exact.
     * The reciprocal product is below2^48; subtraction stays nonnegative,<p. */
    uint32_t quotient = (uint32_t)(((uint64_t)value * reciprocal) >> 32);
    return value - quotient * prime;
}

static uint32_t interval_mod(uint32_t value, uint32_t prime, uint32_t reciprocal) {
    uint32_t quotient = (uint32_t)(((uint64_t)value * reciprocal) >> 32);
    uint32_t product = quotient * prime;
    /* For x<524288 and p<32768, ceil-reciprocal q is exact or one too
     * large. q*p<=x+p<557056 fits u32. Repair that single overestimate;
     * unsigned subtraction/addition also handles its wrapped residue. */
    return value - product + (product > value ? prime : 0);
}

#if NQS_NEON
static inline __attribute__((always_inline)) uint32x4_t report_remainders(
    uint32x4_t offset, uint32x4_t inverse, uint32x4_t primes, int repair) {
    uint64x2_t low = vmull_u32(vget_low_u32(offset), vget_low_u32(inverse));
    uint64x2_t high = vmull_u32(vget_high_u32(offset), vget_high_u32(inverse));
    /* UZP2 retains each product's upper word in the original prime order. */
    uint32x4_t quotient = vuzp2q_u32(vreinterpretq_u32_u64(low),
                                     vreinterpretq_u32_u64(high));
    uint32x4_t residue = vmlsq_u32(offset, quotient, primes);
    if (repair) {
        /* q*p<=offset+p<557056 for all registered interval domains.
         * Correct the single possible ceil-reciprocal overestimate. */
        uint32x4_t product = vmulq_u32(quotient, primes);
        residue = vaddq_u32(residue,
            vandq_u32(vcgtq_u32(product, offset), primes));
    }
    return residue;
}
#endif

static void mark_pair(uint8_t *sieve, uint32_t p, uint32_t first,
                      uint32_t second, uint8_t weight) {
    if (first == second) {
        for (; first < NQS_BLOCK; first += p) sieve[first] -= weight;
        return;
    }
    if (first > second) {
        uint32_t swap = first; first = second; second = swap;
    }
    /* Ordered roots differ by less than p. Testing the later root permits
     * four independent byte updates per loop, followed by at most one pair
     * and one final early-root hit. With p < 32768 every intermediate is
     * below 4*32768, including the terminating comparisons. */
    uint32_t step = 2 * p;
    for (; second + p < NQS_BLOCK; first += step, second += step) {
        sieve[first] -= weight;
        sieve[second] -= weight;
        sieve[first + p] -= weight;
        sieve[second + p] -= weight;
    }
    if (second < NQS_BLOCK) {
        sieve[first] -= weight;
        sieve[second] -= weight;
        first += p;
    }
    if (first < NQS_BLOCK) sieve[first] -= weight;
}

int nqs_debug_mark_pair(uint8_t *sieve, uint32_t prime, uint32_t first,
                         uint32_t second, uint32_t weight) {
    if (!sieve || prime < 2 || prime >= NQS_BLOCK || first >= prime
        || second >= prime || weight > 255) return 0;
    mark_pair(sieve, prime, first, second, (uint8_t)weight);
    return 1;
}

uint32_t nqs_debug_mod32(nqs_context *ctx, uint32_t index, uint32_t value) {
    if (!ctx || index >= ctx->base.trial || value >= NQS_BLOCK) return NQS_NONE;
    return small_mod(value, ctx->base.prime[index], ctx->base.reciprocal[index]);
}

uint32_t nqs_debug_mod32_global(nqs_context *ctx, uint32_t index, uint32_t value) {
    if (!ctx || index >= ctx->base.trial || value >= 2 * NQS_BLOCK) return NQS_NONE;
    return small_mod(value, ctx->base.prime[index], ctx->base.reciprocal[index]);
}

static uint32_t hit_prime(nqs_hit hit) { return hit >> 16; }
static uint32_t hit_offset(nqs_worker *w, nqs_hit hit) {
    return hit & (NQS_WIDE_DIRECT ? w->offset_mask : UINT16_MAX);
}

#if NQS_NEON
typedef struct {
    nqs_hit *hits;
    uint32_t capacity, stride, width, global, count[2];
} nqs_compression;

static inline __attribute__((always_inline)) int append_compressed(
    nqs_compression *sink, uint32_t block, uint32x4_t words, uint32x4_t selected,
    int registered) {
    static const uint32_t lane_bits[4] = {1, 2, 4, 8};
    static const uint8_t population[16] = {0, 1, 1, 2, 1, 2, 2, 3,
                                         1, 2, 2, 3, 2, 3, 3, 4};
    uint32_t mask = vaddvq_u32(vandq_u32(selected, vld1q_u32(lane_bits)));
    if (!(NQS_BRANCHFREE_HITS && registered) && !mask) return 1;
    uint32_t count = sink->count[block];
    /* The sixteen four-bit populations fit in one u64. The mask is 0..15,
     * so its nibble shift is 0..60; no variable shift reaches the word width.
     * This alternative removes the dependent population-table byte load. */
    uint32_t added = NQS_PACKED_HIT_COUNT
        ? (uint32_t)((UINT64_C(0x4332322132212110) >> (4 * mask)) & 15)
        : population[mask];
    if (!(NQS_BRANCHFREE_HITS && registered) && count + added > sink->capacity) return 0;
    uint8x16_t packed = vqtbl1q_u8(vreinterpretq_u8_u32(words),
                                  vld1q_u8(compression_masks[mask]));
    /* Full stores may touch three unused words. The registered stride has
     * four guard words; only the actual population enters later recovery. */
    vst1q_u32(sink->hits + (size_t)block * sink->stride + count,
               vreinterpretq_u32_u8(packed));
    sink->count[block] = count + added;
    return 1;
}

static inline __attribute__((always_inline)) int append_full_first(
    nqs_compression *sink, uint32x4_t words, int registered) {
    uint32_t count = sink->count[0];
    if (!(NQS_BRANCHFREE_HITS && registered) && count + 4 > sink->capacity) return 0;
    vst1q_u32(sink->hits + count, words);
    sink->count[0] = count + 4;
    return 1;
}

static inline __attribute__((always_inline)) int compress_roots(nqs_compression *sink, uint32x4_t positions,
                            uint32x4_t primes, uint32x4_t tags, uint32_t rounds,
                            int registered) {
    const uint32x4_t block = vdupq_n_u32(NQS_BLOCK);
    uint32_t extent = NQS_WIDE_DIRECT ? sink->width : 2 * NQS_BLOCK;
    const uint32x4_t width = vdupq_n_u32(extent);
    const uint32x4_t offsets = vdupq_n_u32(NQS_BLOCK - 1);
    uint32x4_t active = vcltq_u32(positions, width);
    if (sink->global) {
        if (!NQS_WIDE_DIRECT || extent == 2 * NQS_BLOCK) {
#if NQS_NB1_FULL_FIRST
            if (rounds == 3) {
#if NQS_NB1_FULL_TRACE
                static _Thread_local unsigned traced;
                if (!traced) {
                    traced = 1;
                    fprintf(stderr, "NQS_NB1_FULL_FIRST executed\n");
                }
#endif
                if (!append_full_first(sink, vorrq_u32(tags, positions), registered)) return 0;
            } else
#endif
            if (!append_compressed(sink, 0, vorrq_u32(tags, positions), active, registered)) return 0;
            if (rounds == 1) return 1;
            positions = vaddq_u32(positions, primes);
            active = vcltq_u32(positions, width);
#if NQS_NB1_FULL_FIRST
            int result = append_compressed(sink, 0, vorrq_u32(tags, positions), active, registered);
            return result && rounds == 3 ? 3 : result;
#else
            return append_compressed(sink, 0, vorrq_u32(tags, positions), active, registered);
#endif
        }
        if (NQS_BOUNDED_WIDE_HITS && rounds >= 2) {
            /* Owner registration proves every p>=width/2. A normalized
             * root has at most two hits; an inactive root or width sentinel
             * stays inactive after +p. With p<=2,000,000, every sum fits u32.
             * Keep the original step/lane order and full-store guards. */
            if (NQS_FULL_FIRST_HITS && rounds == 3) {
                /* Registration proves valid normalized roots and every
                 * p<width, so the first mask is exactly15. No compaction
                 * or mask reduction is needed; word/lane order is identical. */
                if (!append_full_first(sink, vorrq_u32(tags, positions),
                                         registered)) return 0;
            } else if (!append_compressed(sink, 0, vorrq_u32(tags, positions),
                                            active, registered)) return 0;
            positions = vaddq_u32(positions, primes);
            active = vcltq_u32(positions, width);
            if (!append_compressed(sink, 0, vorrq_u32(tags, positions),
                                      active, registered)) return 0;
            return NQS_FULL_FIRST_HITS && rounds == 3 ? 3 : 2;
        }
        /* NB4 admits at most eight hits per root; NB1 at most two. Advancing
         * only active lanes preserves the width sentinel and proves every
         * sum below width+p<=2,262,144, within u32. */
        do {
            if (!append_compressed(sink, 0, vorrq_u32(tags, positions), active, registered)) return 0;
            if (rounds == 1) break;
            positions = vaddq_u32(positions, vandq_u32(primes, active));
            active = vcltq_u32(positions, width);
        } while (vmaxvq_u32(active));
        return 1;
    }
    while (vmaxvq_u32(active)) {
        uint32x4_t first = vcltq_u32(positions, block);
        uint32x4_t second = vbicq_u32(active, first);
        uint32x4_t words = vorrq_u32(tags, vandq_u32(positions, offsets));
        if (!append_compressed(sink, 0, words, first, registered)
            || !append_compressed(sink, 1, words, second, registered)) return 0;
        positions = vaddq_u32(positions, vandq_u32(primes, active));
        active = vcltq_u32(positions, width);
    }
    return 1;
}

static uint32x4_t translated_roots(uint32x4_t roots, uint32x4_t shifts,
                                    uint32x4_t primes, uint32x4_t valid,
                                    uint32_t sentinel) {
    uint32x4_t value = vaddq_u32(vandq_u32(roots, valid),
                                 vandq_u32(shifts, valid));
    value = vsubq_u32(value, vandq_u32(vcgeq_u32(value, primes), primes));
    return vbslq_u32(valid, value, vdupq_n_u32(sentinel));
}

static uint32x4_t advanced_roots(uint32x4_t roots, uint32x4_t deltas,
                                  uint32x4_t primes) {
    /* Family registration proves valid roots and p<=2,000,000. Even when
     * a reverse zero delta is represented by p, r+d<=2p-1<4,000,000 fits u32.
     * One subtraction gives canonical roots before coordinate translation. */
    uint32x4_t value = vaddq_u32(roots, deltas);
    return vsubq_u32(value, vandq_u32(vcgeq_u32(value, primes), primes));
}

static int prepare_compressed(nqs_worker *w) {
#if NQS_PREPARATION_TIMINGS
    uint64_t timing_start = nqs_clock(), timing_roots = 0;
#endif
    nqs_context *ctx = w->ctx;
    nqs_base *base = &ctx->base;
    static const uint32_t lane_tags[3][4] = {
        {0, 1U << 16, 2U << 16, 3U << 16},
        {0, 1U << 17, 2U << 17, 3U << 17},
        {0, 1U << 18, 2U << 18, 3U << 18}};
    uint32_t bits = NQS_WIDE_DIRECT ? w->offset_bits : 16;
    uint32_t width = NQS_WIDE_DIRECT ? w->interval_width : 2 * NQS_BLOCK;
    uint32x4_t lanes = vld1q_u32(lane_tags[bits - 16]);
    const uint32x4_t none = vdupq_n_u32(NQS_NONE);
    uint32_t vectors = 0;
    initialize_interval(w, width);
    memset(w->hit_count, 0, sizeof(w->hit_count));
    w->large_vectors = 0;
    /* Keep counters outside the worker object while writing its hit buffers.
     * Their ownership is disjoint; flush the exact prefix on every exit. */
    nqs_compression sink = {w->hits, w->hit_capacity, w->hit_stride,
                             width, w->global_hits, {0, 0}};
    /* These controls are immutable during preparation; only root and hit
     * arrays change. Retain the delta row before those stores obscure that
     * ownership from alias analysis. Pending is cleared by the caller. */
    uint32_t pending = w->poly.large_pending;
    uint32_t subtract = w->poly.large_subtract;
    uint32_t ordinary = w->poly.defer_large;
    uint32_t retained = w->global_hits && ordinary;
    uint32_t translate = !retained || !pending;
    w->interval_roots = retained;
    const uint32_t *delta_row = pending
        ? w->poly.increments + (size_t)(pending - 1) * base->count : NULL;
    int result = 1;
    for (uint32_t g = 0; g < w->direct_groups; ++g) {
        if (!(g & 15) && atomic_load_explicit(&ctx->stop, memory_order_relaxed)) goto finished;
        uint32_t start = base->medium + 16 * g;
        uint8_t weight = base->large_weights[g];
        if (weight) {
#if NQS_UNROLL_ROOT_QUARTERS
            /* The four quarters share one registered group and stop site.
             * Constant quarter tags trade loop overhead for code size. */
#pragma clang loop unroll(full)
#endif
            for (uint32_t quarter = 0; quarter < 4; ++quarter) {
                uint32_t i = start + 4 * quarter;
                uint32x4_t primes = vld1q_u32(base->prime + i);
                uint32x4_t r1 = vld1q_u32(w->poly.root1 + i);
                uint32x4_t r2 = vld1q_u32(w->poly.root2 + i);
                if (delta_row) {
                    uint32x4_t delta = vld1q_u32(delta_row + i);
                    if (!subtract) delta = vsubq_u32(primes, delta);
                    r1 = advanced_roots(r1, delta, primes);
                    r2 = advanced_roots(r2, delta, primes);
                    vst1q_u32(w->poly.root1 + i, r1);
                    vst1q_u32(w->poly.root2 + i, r2);
                }
                if (ordinary) {
                    if (translate) {
                        uint32x4_t shifts = vld1q_u32(base->block_shift + i);
                        r1 = advanced_roots(r1, shifts, primes);
                        r2 = advanced_roots(r2, shifts, primes);
                        if (retained) {
                            /* The fixed interval shift commutes with every
                             * Gray delta modulo p. Convert once per family;
                             * later deferred updates already start here. */
                            vst1q_u32(w->poly.root1 + i, r1);
                            vst1q_u32(w->poly.root2 + i, r2);
                        }
                    }
                } else {
                    uint32x4_t shifts = vld1q_u32(base->block_shift + i);
                    uint32x4_t valid1 = vmvnq_u32(vceqq_u32(r1, none));
                    uint32x4_t valid2 = vbicq_u32(valid1,
                        vorrq_u32(vceqq_u32(r2, none), vceqq_u32(r1, r2)));
                    r1 = translated_roots(r1, shifts, primes, valid1, width);
                    r2 = translated_roots(r2, shifts, primes, valid2, width);
                }
                uint32_t tag = ((uint32_t)weight << 24) | (quarter << (bits + 2));
                uint32_t rounds = g >= base->single_hit_group ? 1
                    : NQS_BOUNDED_WIDE_HITS && g >= base->two_hit_group ? 2 : 0;
                /* The sorted next group's first prime is below width.
                 * Thus all16 current primes are too; the crossover group
                 * stays general. Ordinary registration proves valid roots. */
                if (NQS_FULL_FIRST_HITS && rounds == 2 && retained
                    && width > 2 * NQS_BLOCK && g + 1 < base->single_hit_group)
                    rounds = 3;
#if NQS_NB1_FULL_FIRST
                /* Sorted next-group p<width proves all current ordinary
                 * roots<width. Keep the crossover group on masked append. */
                if (width == 2 * NQS_BLOCK && retained
                    && g + 1 < base->single_hit_group) rounds = 3;
#endif
                uint32x4_t tags = vorrq_u32(vdupq_n_u32(tag), lanes);
                /* Registered p<=2,000,000 and r,shift<p prove their sum
                 * below4,000,000. Only in-range roots advance; x+p is
                 * below2,262,144. Invalid lanes stay at the width sentinel,
                 * never UINT32_MAX plus p, which could wrap into range. */
                /* p>=32768 bounds each root to 2*blocks hits. Across the
                 * registered FB, a global list needs <=4*blocks*FB words;
                 * each non-global block list needs <=2*FB. These are the
                 * owner capacities. Four guard words cover every full store,
                 * including an empty mask at capacity. Only this path is sealed. */
                if (!compress_roots(&sink, r1, primes, tags, rounds, 1)
                    || !compress_roots(&sink, r2, primes, tags, rounds, 1)) {
                    result = 0;
                    goto finished;
                }
                ++vectors;
            }
        } else {
            uint32_t end = start + 16;
            if (end > base->count) end = base->count;
            for (uint32_t i = start; i < end; ++i) {
                advance_large_scalar(w, i);
                if (w->poly.root1[i] == NQS_NONE) continue;
                uint32_t p = base->prime[i];
                uint32_t tag = ((uint32_t)base->logp[i] << 24) | ((i - start) << bits);
                for (uint32_t which = 0; which < 2; ++which) {
                    if (which && w->poly.root2[i] == w->poly.root1[i]) continue;
                    for (uint32_t x = first_root(w, i, which, 0); x < width; x += p) {
                        uint32_t b = w->global_hits ? 0 : x / NQS_BLOCK;
                        uint32_t count = sink.count[b]++;
                        if (count >= sink.capacity) {
                            result = 0;
                            goto finished;
                        }
                        uint32_t offset = w->global_hits ? x : x % NQS_BLOCK;
                        sink.hits[(size_t)b * sink.stride + count] = tag | offset;
                    }
                }
            }
        }
        w->group_ends[g] = sink.count[0];
        if (!w->global_hits)
            w->group_ends[w->direct_groups + g] = sink.count[1];
    }
#if NQS_PREPARATION_TIMINGS
    timing_roots = nqs_clock();
#endif
    uint32_t lists = w->global_hits ? 1 : 2;
    for (uint32_t block = 0; block < lists; ++block) {
        nqs_hit *hits = sink.hits + (size_t)block * sink.stride;
        uint8_t *sieve = w->interval + (size_t)block * NQS_BLOCK;
        /* The completed list and count are private to this worker. Interval
         * stores cannot alias the count; retain that bound across the loop. */
        uint32_t count = sink.count[block];
        uint32_t mask = NQS_WIDE_DIRECT ? w->offset_mask : UINT16_MAX;
        for (uint32_t j = 0; j < count; ++j)
            sieve[hits[j] & mask] -= (uint8_t)(hits[j] >> 24);
    }
#if NQS_PREPARATION_TIMINGS
    uint64_t timing_paint = nqs_clock();
    if (timing_roots >= timing_start && timing_paint >= timing_roots) {
        preparation_root_ns += timing_roots - timing_start;
        preparation_paint_ns += timing_paint - timing_roots;
        ++preparation_calls;
    }
#endif
    w->large_vectors = vectors;
    /* A pending delta advances every completed vector once. Counts are
     * published only after full preparation; early exits keep their prefix. */
    if (pending) w->root_vectors += vectors;
finished:
#if NQS_PREPARATION_TIMINGS
    if (!timing_roots) ++preparation_aborts;
#endif
    w->hit_count[0] = sink.count[0];
    w->hit_count[1] = sink.count[1];
    if (NQS_SPARSE_HIT_COMPARE && NQS_GROUP_HIT_FILTER && w->global_hits
        && sink.count[0] <= sink.capacity) {
        /* The count is sealed and the registered stride has four guard
         * words. Initialize only this tail; no payload or next list changes. */
        for (uint32_t j = 0; j < 4; ++j) w->hits[sink.count[0] + j] = NQS_NONE;
    }
    return result;
}
#endif

static int prepare_interval(nqs_worker *w) {
    if (NQS_CARRIED_MEDIUM) w->medium_next_block = 0;
#if NQS_NEON
    if (w->direct_groups) {
        int ok = prepare_compressed(w);
        if (ok && !atomic_load_explicit(&w->ctx->stop, memory_order_relaxed))
            w->poly.large_pending = 0;
        return ok;
    }
#endif
    nqs_context *ctx = w->ctx;
    uint32_t blocks = 2 * ctx->config.blocks, width = blocks * NQS_BLOCK;
    uint32_t counts[16] = {0};
    _Static_assert(sizeof(counts) == sizeof(w->hit_count),
                   "private bucket counts must cover every registered block");
    uint32_t capacity = w->hit_capacity, stride = w->hit_stride;
    uint32_t global = w->global_hits;
    uint32_t begin = ctx->base.medium, end = ctx->base.count;
    const uint32_t *primes = ctx->base.prime;
    nqs_hit *hits = w->hits;
    uint8_t *interval = w->interval;
    const uint8_t *weights = ctx->base.logp;
    int ok = 1;
    /* Worker buffers occupy separate allocations; these pointers and weights
     * stay fixed during preparation. Local counts cannot alias hit stores.
     * Commit partial counts on every exit, preserving stop/failure state. */
    initialize_interval(w, width);
    for (uint32_t i = begin; i < end; ++i) {
        if (!(i & 255)
            && atomic_load_explicit(&ctx->stop, memory_order_relaxed)) goto finished;
        advance_large_scalar(w, i);
        if (w->poly.root1[i] == NQS_NONE) continue;
        uint32_t p = primes[i];
        uint8_t weight = weights[i];
        for (uint32_t which = 0; which < 2; ++which) {
            if (which && w->poly.root2[i] == w->poly.root1[i]) continue;
            for (uint32_t x = first_root(w, i, which, 0); x < width; x += p) {
                uint32_t b = global ? 0 : x / NQS_BLOCK;
                uint32_t count = counts[b]++;
                if (count >= capacity) { ok = 0; goto finished; }
                /* Scatter while the prime, weight and position are already
                 * available; retain only the compact recovery provenance.
                 * Byte subtraction commutes modulo 256, so later medium
                 * marking produces the same scores in every block. */
                interval[x] -= weight;
                uint32_t offset = global ? x : x % NQS_BLOCK;
                hits[(size_t)b * stride + count] = (i << 16) | offset;
            }
        }
    }
    w->poly.large_pending = 0;
finished:
    memcpy(w->hit_count, counts, sizeof(counts));
    return ok;
}

int nqs_debug_compression(uint32_t mask, const uint32_t *input, uint32_t *output,
                            uint32_t capacity, uint32_t *count) {
    if (!input || !output || !count || mask > 15 || capacity > 4) return 0;
    *count = 0;
#if NQS_NEON
    if (pthread_once(&compression_once, initialize_compression)) return 0;
    uint32_t lanes[4];
    for (uint32_t lane = 0; lane < 4; ++lane)
        lanes[lane] = mask & (1U << lane) ? UINT32_MAX : 0;
    nqs_compression sink = {output, capacity, capacity + 4, 0, 0, {0, 0}};
    if (!append_compressed(&sink, 0, vld1q_u32(input), vld1q_u32(lanes), 0)) return 0;
    *count = sink.count[0];
#else
    uint32_t values[4], next = 0;
    for (uint32_t lane = 0; lane < 4; ++lane)
        if (mask & (1U << lane)) values[next++] = input[lane];
    if (next > capacity) return 0;
    memcpy(output, values, (size_t)next * sizeof(uint32_t));
    *count = next;
#endif
    return 1;
}

int nqs_debug_global_roots(const uint32_t *primes, const uint32_t *positions,
                            uint32_t *output, size_t length, uint32_t *count) {
    if (!primes || !positions || !output || length != 12 || !count) return 0;
    uint32_t single = 1;
#if NQS_NEON && NQS_NB1_FULL_FIRST
    uint32_t full = 1;
#endif
    for (uint32_t i = 0; i < 4; ++i) {
        if (primes[i] < NQS_BLOCK || primes[i] > 2000000
            || (positions[i] >= primes[i] && positions[i] != 2 * NQS_BLOCK)) return 0;
        if (primes[i] < 2 * NQS_BLOCK) single = 0;
#if NQS_NEON && NQS_NB1_FULL_FIRST
        if (primes[i] >= 2 * NQS_BLOCK || positions[i] >= primes[i]) full = 0;
#endif
    }
    *count = 0;
#if NQS_NEON
    if (pthread_once(&compression_once, initialize_compression)) return 0;
    nqs_compression sink = {output, 8, 12, 2 * NQS_BLOCK, 1, {0, 0}};
    static const uint32_t tags[4] = {17U << 24, (17U << 24) | (1U << 16),
                                    (17U << 24) | (2U << 16), (17U << 24) | (3U << 16)};
#if NQS_NB1_FULL_FIRST
    uint32_t rounds = full ? 3 : single;
    int result = compress_roots(&sink, vld1q_u32(positions), vld1q_u32(primes),
                                  vld1q_u32(tags), rounds, 0);
    if (!result) return 0;
    *count = sink.count[0];
    return result == 3 ? 4 : 2;
#else
    if (!compress_roots(&sink, vld1q_u32(positions), vld1q_u32(primes),
                         vld1q_u32(tags), single, 0)) return 0;
    *count = sink.count[0];
    return 2;
#endif
#else
    for (uint32_t round = 0; round < (single ? 1U : 2U); ++round)
        for (uint32_t lane = 0; lane < 4; ++lane) {
            uint32_t position = positions[lane] + round * primes[lane];
            if (position < 2 * NQS_BLOCK)
                output[(*count)++] = (17U << 24) | (lane << 16) | position;
        }
    return 1;
#endif
}

#if NQS_NEON
static uint16x8_t narrow_eight(const uint32_t *values) {
    return vcombine_u16(vmovn_u32(vld1q_u32(values)),
                        vmovn_u32(vld1q_u32(values + 4)));
}

static inline __attribute__((always_inline)) void split_pairs(
    uint8_t *scores, uint16x8_t first, uint16x8_t second, uint8_t weight) {
    uint16_t roots1[8], roots2[8];
    vst1q_u16(roots1, first); vst1q_u16(roots2, second);
    for (uint32_t lane = 0; lane < 8; ++lane) {
        scores[roots1[lane]] -= weight;
        scores[roots2[lane]] -= weight;
    }
}

static inline __attribute__((always_inline)) void split_score_body(uint8_t *scores, uint8_t *sink,
                                uint16x8_t primes, uint16x8_t first,
                                uint16x8_t second, uint8_t weight,
                                uint32_t passes, uint16_t *next_first,
                                uint16_t *next_second) {
    const uint16x8_t width = vdupq_n_u16(NQS_BLOCK);
    for (uint32_t pass = 0; pass < passes; ++pass) {
        split_pairs(scores, first, second, weight);
        first = vaddq_u16(first, primes);
        second = vaddq_u16(second, primes);
    }
    uint32_t cursor = 0;
    uint16x8_t active = vcltq_u16(second, width);
    while (vmaxvq_u16(active)) {
        uint16_t roots1[8], roots2[8];
        vst1q_u16(roots1, first); vst1q_u16(roots2, second);
        for (uint32_t lane = 0; lane < 8; ++lane) {
            /* Both global blocks are still live. A private stack sink avoids
             * changing another block when only some progressions continue. */
            uint8_t *a = roots2[lane] < NQS_BLOCK
                         ? scores + roots1[lane] : sink + cursor + lane;
            uint8_t *b = roots2[lane] < NQS_BLOCK
                         ? scores + roots2[lane] : sink + cursor + 8 + lane;
            *a -= weight; *b -= weight;
        }
        uint16x8_t step = vandq_u16(primes, active);
        first = vaddq_u16(first, step);
        second = vaddq_u16(second, step);
        active = vcltq_u16(second, width);
        cursor = (cursor + 16) & 127;
    }
    uint16_t roots[8];
    vst1q_u16(roots, first);
    for (uint32_t lane = 0; lane < 8; ++lane) {
        uint8_t *target = roots[lane] < NQS_BLOCK
                          ? scores + roots[lane] : sink + cursor + lane;
        *target -= weight;
    }
    if (next_first) {
        /* The paired walk leaves high in [B,B+p). Low needs at most one
         * last step to reach that range. Every addition is <=65534 because
         * B=32768 and p<32768. Subtracting B gives exact next-block roots
         * in [0,p), with no u16 wrap; their relative order may change. */
        first = vaddq_u16(first, vandq_u16(primes, vcltq_u16(first, width)));
        vst1q_u16(next_first, vsubq_u16(first, width));
        vst1q_u16(next_second, vsubq_u16(second, width));
    }
}

static void split_scores(uint8_t *scores, uint8_t *sink,
                          uint16x8_t primes, uint16x8_t first,
                          uint16x8_t second, uint8_t weight, uint32_t passes) {
    split_score_body(scores, sink, primes, first, second, weight, passes, NULL, NULL);
}

static void split_carried_scores(uint8_t *scores, uint8_t *sink,
                                  uint16x8_t primes, uint16x8_t first,
                                  uint16x8_t second, uint8_t weight, uint32_t passes,
                                  uint16_t *next_first, uint16_t *next_second) {
    split_score_body(scores, sink, primes, first, second, weight, passes,
                      next_first, next_second);
}

static void mark_split(nqs_worker *w, uint32_t i, uint32_t block, int carried) {
    nqs_base *base = &w->ctx->base;
    uint16x8_t primes = narrow_eight(base->prime + i);
    uint16x8_t first, second;
    if (NQS_CARRIED_MEDIUM && carried) {
        first = vld1q_u16(w->medium_roots + i);
        second = vld1q_u16(w->medium_roots + base->medium + i);
    } else {
        uint16x8_t shift = narrow_eight(base->block_shift + (size_t)block * base->count + i);
        first = vaddq_u16(narrow_eight(w->poly.root1 + i), shift);
        second = vaddq_u16(narrow_eight(w->poly.root2 + i), shift);
        first = vsubq_u16(first, vandq_u16(vcgeq_u16(first, primes), primes));
        second = vsubq_u16(second, vandq_u16(vcgeq_u16(second, primes), primes));
    }
    uint16x8_t low = vminq_u16(first, second), high = vmaxq_u16(first, second);
    /* Registered valid/distinct roots and p<32768 give r+shift<=65532.
     * K=floor(32768/maxp)=ceil(2^32/maxp)>>17 by the reciprocal proof.
     * For j<K, r+j*p<=(j+1)*maxp-1<32768. Each last active addition is
     * at most 32767+32767=65534, so no u16 progression can wrap. */
    if (NQS_CARRIED_MEDIUM && w->medium_roots)
        split_carried_scores(w->sieve, w->small_sink, primes, low, high,
                              base->logp[i], base->reciprocal[i + 7] >> 17,
                              w->medium_roots + i, w->medium_roots + base->medium + i);
    else
        split_scores(w->sieve, w->small_sink, primes, low, high,
                       base->logp[i], base->reciprocal[i + 7] >> 17);
}

static void mark_lanes(uint8_t *sieve, uint16x8_t first, uint16x8_t second,
                       uint16x8_t mask, const uint8_t *weights, int both) {
    uint16_t roots1[8], roots2[8];
    vst1q_u16(roots1, first);
    vst1q_u16(roots2, second);
    uint64_t lanes = vget_lane_u64(vreinterpret_u64_u8(vmovn_u16(mask)), 0)
                     & UINT64_C(0x0101010101010101);
    while (lanes) {
        uint32_t lane = (uint32_t)__builtin_ctzll(lanes) >> 3;
        sieve[roots1[lane]] -= weights[lane];
        if (both) sieve[roots2[lane]] -= weights[lane];
        lanes &= lanes - 1;
    }
}

static int mark_eight(nqs_worker *w, uint32_t i, uint32_t block) {
    nqs_base *base = &w->ctx->base;
    uint16x8_t first = narrow_eight(w->poly.root1 + i);
    uint16x8_t second = narrow_eight(w->poly.root2 + i);
    const uint16x8_t width = vdupq_n_u16(NQS_BLOCK);
    uint16x8_t valid = vmvnq_u16(vceqq_u16(first, vdupq_n_u16(UINT16_MAX)));
    /* A repeated valid root is marked once by the scalar paired helper.
     * Invalid roots narrow to 0xffff and never read uninitialized deltas. */
    if (vmaxvq_u16(vandq_u16(valid, vceqq_u16(first, second)))) return 0;
    if (!vmaxvq_u16(valid)) return 1;
    uint16x8_t primes = vandq_u16(narrow_eight(base->prime + i), valid);
    uint16x8_t shifts = vandq_u16(
        narrow_eight(base->block_shift + (size_t)block * base->count + i), valid);
    first = vaddq_u16(vandq_u16(first, valid), shifts);
    second = vaddq_u16(vandq_u16(second, valid), shifts);
    first = vsubq_u16(first, vandq_u16(vcgeq_u16(first, primes), primes));
    second = vsubq_u16(second, vandq_u16(vcgeq_u16(second, primes), primes));
    uint16x8_t low = vminq_u16(first, second);
    second = vbslq_u16(valid, vmaxq_u16(first, second), width);
    first = vbslq_u16(valid, low, width);
    /* p<32768 and normalized r,shift<p prove r+shift<=65532. Each marked
     * root is advanced only while <32768, so its last value is at most
     * 32767+p<=65534. No u16 arithmetic wraps. Invalid lanes have p=0 and
     * point at the one-byte guard, saved/restored by mark_medium. */
    const uint8_t *weights = base->logp + i;
    uint32_t largest = base->prime[i + 7];
    uint32_t passes = largest <= NQS_BLOCK / 3 ? 3 : largest <= NQS_BLOCK / 2 ? 2 : 1;
    /* For every lane r<p and passes*p<=32768, so these paired hits need
     * no per-lane bounds test. Crossover groups use their largest prime. */
    for (uint32_t pass = 0; pass < passes; ++pass) {
        uint16_t roots1[8], roots2[8];
        vst1q_u16(roots1, first);
        vst1q_u16(roots2, second);
        for (uint32_t lane = 0; lane < 8; ++lane) {
            w->sieve[roots1[lane]] -= weights[lane];
            w->sieve[roots2[lane]] -= weights[lane];
        }
        first = vaddq_u16(first, primes);
        second = vaddq_u16(second, primes);
    }

    uint16x8_t active = vcltq_u16(second, width);
    while (vmaxvq_u16(active)) {
        mark_lanes(w->sieve, first, second, active, weights, 1);
        uint16x8_t steps = vandq_u16(primes, active);
        first = vaddq_u16(first, steps);
        second = vaddq_u16(second, steps);
        active = vcltq_u16(second, width);
    }
    mark_lanes(w->sieve, first, second, vcltq_u16(first, width), weights, 0);
    return 1;
}
#endif

static void mark_prime(nqs_worker *w, uint32_t i, uint32_t block) {
    if (w->poly.root1[i] == NQS_NONE) return;
    mark_pair(w->sieve, w->ctx->base.prime[i], first_root(w, i, 0, block),
              first_root(w, i, 1, block), w->ctx->base.logp[i]);
}

static uint32_t mark_medium(nqs_worker *w, uint32_t block) {
    nqs_context *ctx = w->ctx;
    w->sieve = w->interval + (size_t)block * NQS_BLOCK;
    uint8_t guard = w->sieve[NQS_BLOCK];
    uint32_t i = ctx->base.small, groups = 0;
    int carried = NQS_CARRIED_MEDIUM && w->medium_roots
                  && block && block == w->medium_next_block;
#if NQS_NEON
    if (NQS_SMALL_SPLIT_SINK) {
        for (; i < ctx->base.trial && (i & 7); ++i) mark_prime(w, i, block);
        for (; i + 8 <= ctx->base.trial; i += 8) {
            if (i < 16384 && (w->poly.split_groups[i >> 9]
                             & (UINT64_C(1) << ((i >> 3) & 63)))) {
                mark_split(w, i, block, carried);
                groups += 1U + (1U << 16);
            } else {
                for (uint32_t j = i; j < i + 8; ++j) mark_prime(w, j, block);
            }
        }
    }
    /* Dense progressions keep both scalar roots in registers. Vector groups
     * start where there are at most four hits per root in a block. */
    for (; i < ctx->base.trial && i < ctx->base.medium; ++i)
        mark_prime(w, i, block);
    for (; i + 8 <= ctx->base.medium; i += 8) {
        if (NQS_MEDIUM_SPLIT_SINK && i < 16384
            && (w->poly.split_groups[i >> 9] & (UINT64_C(1) << ((i >> 3) & 63)))) {
            mark_split(w, i, block, carried);
            groups += 1U + (1U << 16);
            continue;
        }
        if (mark_eight(w, i, block)) { ++groups; continue; }
        for (uint32_t j = i; j < i + 8; ++j) mark_prime(w, j, block);
    }
#endif
    for (; i < ctx->base.medium; ++i) mark_prime(w, i, block);
    /* For all but the final block the guard is the next block's first byte,
     * which already contains its direct-scatter score and must be preserved. */
    w->sieve[NQS_BLOCK] = guard;
    if (NQS_CARRIED_MEDIUM && w->medium_roots) {
        w->medium_next_block = block + 1;
        if (carried) w->medium_carried_groups += groups >> 16;
    }
    /* There are at most 2048 groups below 32768. The low 16-bit total and high 16-bit
     * split-kernel counts cannot carry into each other. Collection ignores
     * this private diagnostic return; no production counters are changed. */
    return groups;
}

static int ranges_overlap(const void *a, size_t a_size, const void *b, size_t b_size) {
    uintptr_t first = (uintptr_t)a, second = (uintptr_t)b;
    return first <= second ? second - first < a_size : first - second < b_size;
}

int nqs_debug_registered_compression(uint32_t mask, uint32_t initial,
                                    const uint32_t *input, uint32_t *output,
                                    size_t length, uint32_t *count) {
    if (!NQS_BRANCHFREE_HITS || !NQS_NEON || mask >= 16 || initial > 8
        || (uint32_t)__builtin_popcount(mask) > 8 - initial
        || !input || !output || !count || length != 12
        || ranges_overlap(input, 16, output, 48)
        || ranges_overlap(input, 16, count, 4)
        || ranges_overlap(output, 48, count, 4)) return 0;
#if NQS_NEON
    if (pthread_once(&compression_once, initialize_compression)) return 0;
    uint32_t lanes[4];
    for (uint32_t lane = 0; lane < 4; ++lane)
        lanes[lane] = mask & (1U << lane) ? UINT32_MAX : 0;
    nqs_compression sink = {output, 8, 12, 0, 1, {initial, 0}};
    /* This fixture validates the same bound before the sealed append,
     * including a zero mask at the logical capacity. */
    if (!append_compressed(&sink, 0, vld1q_u32(input), vld1q_u32(lanes), 1)) return 0;
    *count = sink.count[0];
    return 1;
#else
    return 0;
#endif
}

uint32_t nqs_debug_mod32_wide(nqs_context *ctx, uint32_t index, uint32_t value) {
    if (!NQS_WIDE_DIRECT || !ctx || index >= ctx->base.medium
        || value >= (ctx->config.blocks > 2 ? 2 * ctx->config.blocks : 4)
                       * NQS_BLOCK) return NQS_NONE;
#if NQS_NEON
    uint32_t begin = index & ~3U;
    if (begin + 4 <= ctx->base.medium) {
        uint32_t residues[4];
        uint32x4_t result = report_remainders(vdupq_n_u32(value),
            vld1q_u32(ctx->base.reciprocal + begin),
            vld1q_u32(ctx->base.prime + begin), ctx->config.blocks > 2);
        vst1q_u32(residues, result);
        return residues[index - begin];
    }
#endif
    return value < 4 * NQS_BLOCK
        ? small_mod(value, ctx->base.prime[index], ctx->base.reciprocal[index])
        : interval_mod(value, ctx->base.prime[index], ctx->base.reciprocal[index]);
}

int nqs_debug_bounded_wide_roots(const uint32_t *primes,
                                 const uint32_t *positions, uint32_t width,
                                 uint32_t *output, size_t length,
                                 uint32_t *count) {
    if (!NQS_WIDE_DIRECT || !primes || !positions || !output || length != 36
        || !count || (width != 4 * NQS_BLOCK && width != 6 * NQS_BLOCK
                      && width != 8 * NQS_BLOCK)) return 0;
    const void *inputs[2] = {primes, positions};
    for (uint32_t j = 0; j < 2; ++j)
        if (ranges_overlap(inputs[j], 16, output, 144)
            || ranges_overlap(inputs[j], 16, count, sizeof(*count))) return 0;
    if (ranges_overlap(output, 144, count, sizeof(*count))) return 0;
    uint32_t minimum = UINT32_MAX;
    for (uint32_t i = 0; i < 4; ++i) {
        if (primes[i] < NQS_BLOCK || primes[i] > 2000000
            || (positions[i] >= primes[i] && positions[i] != width)) return 0;
        if (primes[i] < minimum) minimum = primes[i];
    }
    uint32_t bits = width == 4 * NQS_BLOCK ? 17 : 18;
#if NQS_NEON
    if (pthread_once(&compression_once, initialize_compression)) return 0;
    nqs_compression sink = {output, 32, 36, width, 1, {0, 0}};
    uint32_t tags[4];
    for (uint32_t i = 0; i < 4; ++i)
        tags[i] = (17U << 24) | (i << bits);
    uint32_t rounds = minimum >= width ? 1
        : NQS_BOUNDED_WIDE_HITS && minimum >= width / 2 ? 2 : 0;
    if (NQS_FULL_FIRST_HITS && rounds == 2) {
        uint32_t full = 1;
        for (uint32_t i = 0; i < 4; ++i)
            if (primes[i] >= width || positions[i] >= width) full = 0;
        if (full) rounds = 3;
    }
    int result = compress_roots(&sink, vld1q_u32(positions), vld1q_u32(primes),
                                  vld1q_u32(tags), rounds, 0);
    if (!result) return 0;
    *count = sink.count[0];
    /* Return the producer's actual branch marker, not a predicted mode. */
    return result == 3 ? 4 : result == 2 ? 2 : 3;
#else
    uint32_t next = 0;
    for (uint32_t step = 0; step < width / NQS_BLOCK; ++step)
        for (uint32_t lane = 0; lane < 4; ++lane) {
            uint64_t position = (uint64_t)positions[lane] + (uint64_t)step * primes[lane];
            if (position < width)
                output[next++] = (17U << 24) | (lane << bits) | (uint32_t)position;
        }
    *count = next;
    return 1;
#endif
}

int nqs_debug_wide_roots(const uint32_t *primes, const uint32_t *positions,
                            uint32_t *output, size_t length, uint32_t *count) {
    if (!NQS_WIDE_DIRECT || !primes || !positions || !output || length != 20
        || !count) return 0;
    const void *inputs[2] = {primes, positions};
    for (uint32_t j = 0; j < 2; ++j)
        if (ranges_overlap(inputs[j], 16, output, 80)
            || ranges_overlap(inputs[j], 16, count, sizeof(*count))) return 0;
    if (ranges_overlap(output, 80, count, sizeof(*count))) return 0;
    uint32_t single = 1;
    for (uint32_t i = 0; i < 4; ++i) {
        if (primes[i] < NQS_BLOCK || primes[i] > 2000000
            || (positions[i] >= primes[i] && positions[i] != 4 * NQS_BLOCK))
            return 0;
        if (primes[i] < 4 * NQS_BLOCK) single = 0;
    }
#if NQS_NEON
    if (pthread_once(&compression_once, initialize_compression)) return 0;
    nqs_compression sink = {output, 16, 20, 4 * NQS_BLOCK, 1, {0, 0}};
    static const uint32_t tags[4] = {17U << 24, (17U << 24) | (1U << 17),
                                    (17U << 24) | (2U << 17), (17U << 24) | (3U << 17)};
    if (!compress_roots(&sink, vld1q_u32(positions), vld1q_u32(primes),
                         vld1q_u32(tags), single, 0)) return 0;
    *count = sink.count[0];
    return 2;
#else
    uint32_t next = 0;
    for (uint32_t step = 0; step < (single ? 1U : 4U); ++step)
        for (uint32_t lane = 0; lane < 4; ++lane) {
            uint64_t position = (uint64_t)positions[lane] + (uint64_t)step * primes[lane];
            if (position < 4 * NQS_BLOCK)
                output[next++] = (17U << 24) | (lane << 17) | (uint32_t)position;
        }
    *count = next;
    return 1;
#endif
}

static int debug_split(uint8_t *scores, size_t length,
                            uint8_t *sink, size_t sink_length,
                            const uint32_t *primes, const uint32_t *first,
                            const uint32_t *second, uint32_t weight,
                            uint32_t limit) {
    if (!scores || length != NQS_BLOCK || !sink || sink_length != 128
        || !primes || !first || !second || weight > 255
        || ranges_overlap(scores, length, sink, sink_length)) return 0;
    const uint32_t *inputs[3] = {primes, first, second};
    for (uint32_t j = 0; j < 3; ++j)
        if (ranges_overlap(scores, length, inputs[j], 8 * sizeof(uint32_t))
            || ranges_overlap(sink, sink_length, inputs[j], 8 * sizeof(uint32_t))) return 0;
    for (uint32_t j = 0; j < 8; ++j)
        if (primes[j] < 2 || primes[j] >= limit || first[j] >= primes[j]
            || second[j] >= primes[j] || first[j] == second[j]
            || (j && primes[j] < primes[j - 1])) return 0;
#if NQS_NEON
    uint16x8_t a = narrow_eight(first), b = narrow_eight(second);
    uint32_t last = primes[7];
    uint32_t reciprocal = (uint32_t)(((UINT64_C(1) << 32) + last - 1) / last);
    split_scores(scores, sink, narrow_eight(primes), vminq_u16(a, b),
                       vmaxq_u16(a, b), (uint8_t)weight, reciprocal >> 17);
    return 2;
#else
    for (uint32_t j = 0; j < 8; ++j)
        mark_pair(scores, primes[j], first[j], second[j], (uint8_t)weight);
    return 1;
#endif
}

int nqs_debug_small_split(uint8_t *scores, size_t length,
                            uint8_t *sink, size_t sink_length,
                            const uint32_t *primes, const uint32_t *first,
                            const uint32_t *second, uint32_t weight) {
    return debug_split(scores, length, sink, sink_length, primes, first, second,
                       weight, 8192);
}

int nqs_debug_medium_split(uint8_t *scores, size_t length,
                            uint8_t *sink, size_t sink_length,
                            const uint32_t *primes, const uint32_t *first,
                            const uint32_t *second, uint32_t weight) {
    return debug_split(scores, length, sink, sink_length, primes, first, second,
                       weight, 32768);
}

static int cofactor_prime(nqs_context *ctx, uint64_t value) {
    uint32_t largest = ctx->base.prime[ctx->base.count - 1];
    if (value <= largest) {
        atomic_fetch_add_explicit(&ctx->counts.verification_failures, 1, memory_order_relaxed);
        nqs_fail(ctx, "fully recovered cofactor retains a factor-base-sized value");
        return 0;
    }
    /* Caller supplies a fully FB-reduced Q residue, or a divisor of it.
     * Every prime <=P dividing Q is in the complete base: ordinary primes
     * have roots of kN, while2 and p|A are divided explicitly. Thus no prime
     * <=P remains. A composite <=P^2 would have such a divisor, so this is
     * an exact certificate, independent of the reporting heuristic. */
    if (value <= ctx->base_square) {
        if (ctx->debug_audit_recovery)
            atomic_fetch_add_explicit(&ctx->certified_primes, 1, memory_order_relaxed);
        return 1;
    }
    if (ctx->debug_audit_recovery)
        atomic_fetch_add_explicit(&ctx->primality_fallbacks, 1, memory_order_relaxed);
    return nqs_prime64(value);
}

#if NQS_DLP_BASE2_REJECT
#if NQS_DLP_BASE2_TRACE
#include <stdio.h>
#endif
static int dlp_composite_candidate(nqs_context *ctx, uint64_t value) {
    /* Primes above the SLP bound are discarded by the original path too.
     * Strong base-two pseudoprimes can also be discarded: an intentional
     * coverage tradeoff, never a certificate for a published relation.
     * Audit diagnostics and smaller general configurations retain exact MR. */
    if (value > ctx->large_bound && !ctx->debug_audit_recovery) {
#if NQS_DLP_BASE2_TRACE
        static _Thread_local unsigned traced;
        if (!traced) {
            traced = 1;
            fprintf(stderr, "NQS_DLP_BASE2_REJECT executed\n");
        }
#endif
        return !nqs_dlp_base2_prp(value);
    }
    return !cofactor_prime(ctx, value);
}
#endif

int nqs_debug_audit_recovery(nqs_context *ctx, uint32_t enabled) {
    if (!ctx || enabled > 1 || !ctx->base.block_shift) return 0;
    pthread_mutex_lock(&ctx->mutex);
    int ok = !ctx->started && !atomic_load_explicit(&ctx->stop, memory_order_relaxed);
    if (ok) {
        ctx->debug_audit_recovery = enabled;
        atomic_store_explicit(&ctx->audited_reports, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->certified_primes, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->rejected_certified_primes, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->primality_fallbacks, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->global_polynomials, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->sparse_polynomials, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->dense_blocks, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->classic_blocks, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->resieve_vectors, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->resieve_scalar, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->credit_checked, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->credit_rejected, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->credit_fallback, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->hit_groups_checked, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->hit_groups_skipped, 0, memory_order_relaxed);
        atomic_store_explicit(&ctx->compared_hit_groups, 0, memory_order_relaxed);
        for (uint32_t i = 0; i < 6; ++i)
            atomic_store_explicit(&ctx->score_counts[i], 0, memory_order_relaxed);
        ctx->debug_stop_resieve = 0;
        ctx->debug_stop_credit = 0;
    }
    pthread_mutex_unlock(&ctx->mutex);
    return ok;
}

int nqs_debug_recovery_counts(nqs_context *ctx, uint64_t *counts, size_t length) {
    if (!ctx || !counts || length != 4) return 0;
    counts[0] = atomic_load_explicit(&ctx->audited_reports, memory_order_relaxed);
    counts[1] = atomic_load_explicit(&ctx->certified_primes, memory_order_relaxed);
    counts[2] = atomic_load_explicit(&ctx->rejected_certified_primes, memory_order_relaxed);
    counts[3] = atomic_load_explicit(&ctx->primality_fallbacks, memory_order_relaxed);
    return 1;
}

int nqs_debug_credit_counts(nqs_context *ctx, uint64_t *counts, size_t length) {
    if (!ctx || !counts || length != 3 || !ctx->debug_audit_recovery) return 0;
    counts[0] = atomic_load_explicit(&ctx->credit_checked, memory_order_relaxed);
    counts[1] = atomic_load_explicit(&ctx->credit_rejected, memory_order_relaxed);
    counts[2] = atomic_load_explicit(&ctx->credit_fallback, memory_order_relaxed);
    return 1;
}

int nqs_debug_stop_credit(nqs_context *ctx, uint32_t reports) {
    if (!ctx || !NQS_SMALL_CREDIT || ctx->config.threads != 1) return 0;
    pthread_mutex_lock(&ctx->mutex);
    int ok = !ctx->started && ctx->debug_audit_recovery
             && !atomic_load_explicit(&ctx->stop, memory_order_relaxed);
    if (ok) ctx->debug_stop_credit = reports;
    pthread_mutex_unlock(&ctx->mutex);
    return ok;
}

int nqs_debug_flow_counts(nqs_context *ctx, uint64_t *counts, size_t length) {
    if (!ctx || !counts || length != 4) return 0;
    counts[0] = atomic_load_explicit(&ctx->global_polynomials, memory_order_relaxed);
    counts[1] = atomic_load_explicit(&ctx->sparse_polynomials, memory_order_relaxed);
    counts[2] = atomic_load_explicit(&ctx->dense_blocks, memory_order_relaxed);
    counts[3] = atomic_load_explicit(&ctx->classic_blocks, memory_order_relaxed);
    return 1;
}

int nqs_debug_certified_prime(nqs_context *ctx, uint64_t value) {
    if (!ctx || ctx->started || !ctx->base_square
        || atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return -1;
    uint32_t largest = ctx->base.prime[ctx->base.count - 1];
    if (value <= largest) return -1;
    for (uint32_t divisor = 2; divisor <= largest; ++divisor)
        if (!(value % divisor)) return -1;
    return cofactor_prime(ctx, value);
}

static int audit_recovered(nqs_worker *w, nqs_candidate *candidate) {
    nqs_context *ctx = w->ctx;
    for (uint32_t i = 0; i < ctx->base.count; ++i) {
        if (!(i & 255) && (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
            || atomic_load_explicit(&ctx->collection_done, memory_order_relaxed))) return 2;
        if (mpz_divisible_ui_p(candidate->remaining, ctx->base.prime[i])) {
            atomic_fetch_add_explicit(&ctx->counts.verification_failures, 1, memory_order_relaxed);
            nqs_fail(ctx, "factor-base recovery left a registered prime divisor");
            return 0;
        }
    }
    atomic_fetch_add_explicit(&ctx->audited_reports, 1, memory_order_relaxed);
    return 1;
}

static int resieve_group(nqs_worker *w, int vector, uint32_t retained_audit) {
    nqs_context *ctx = w->ctx;
    if (!(NQS_HOIST_AUDIT ? retained_audit : ctx->debug_audit_recovery)) return 1;
    if (vector) ++w->resieve_vectors;
    else ++w->resieve_scalar;
    if (ctx->debug_stop_resieve
        && w->resieve_vectors + w->resieve_scalar >= ctx->debug_stop_resieve) {
        atomic_store_explicit(&ctx->stop, 1, memory_order_relaxed);
        return 0;
    }
    return 1;
}

#if NQS_REPORT_INVERSE && NQS_NEON
typedef struct {
    uint32x4_t inverse, first, second, first_limit, second_limit;
} nqs_inverse_reports;

static inline __attribute__((always_inline)) nqs_inverse_reports inverse_reports(
    uint32x4_t primes, uint32x4_t inverse, uint32x4_t reciprocal,
    uint32x4_t first, uint32x4_t second, uint32x4_t shift) {
    uint32x4_t none = vdupq_n_u32(NQS_NONE);
    uint32x4_t limit = vandq_u32(reciprocal, vcgtq_u32(inverse, vdupq_n_u32(0)));
    uint32x4_t origin = vsubq_u32(vaddq_u32(primes, primes), shift);
    nqs_inverse_reports group = {
        inverse,
        vmulq_u32(vsubq_u32(origin, first), inverse),
        vmulq_u32(vsubq_u32(origin, second), inverse),
        vandq_u32(limit, vmvnq_u32(vceqq_u32(first, none))),
        vandq_u32(limit, vmvnq_u32(vceqq_u32(second, none)))
    };
#if defined(__clang__) || defined(__GNUC__)
    /* Keep invariant root products outside the report loop. Reassociation
     * otherwise distributes the shared product back into two per-report
     * multiplies. This register-only identity emits no instructions and
     * constrains neither memory access nor cooperative stop observation. */
    __asm__("" : "+w"(group.first), "+w"(group.second));
#endif
    return group;
}

static inline __attribute__((always_inline)) uint32x4_t inverse_report_selected(
    const nqs_inverse_reports *group, uint32x4_t offset) {
    /* For odd p, x is divisible by p iff low32(x*p^-1) is below
     * ceil(2^32/p). Here x=offset+2p-shift-root lies in [2,589824),
     * since offset<524288 and shift,root<p<32768. One low-word product
     * is shared by both roots; their invariant products were hoisted.
     * Missing roots and the already-removed prime2 have zero limits. */
    uint32x4_t product = vmulq_u32(offset, group->inverse);
    return vorrq_u32(
        vcltq_u32(vaddq_u32(product, group->first), group->first_limit),
        vcltq_u32(vaddq_u32(product, group->second), group->second_limit));
}
#endif

uint32_t nqs_debug_report_inverse(const uint32_t *primes, const uint32_t *first,
                                   const uint32_t *second, const uint32_t *shifts,
                                   uint32_t offset) {
    if (!NQS_REPORT_INVERSE || !primes || !first || !second || !shifts
        || offset >= 524288) return 0;
#if NQS_REPORT_INVERSE
    uint32_t inverses[4], reciprocals[4];
    for (uint32_t lane = 0; lane < 4; ++lane) {
        uint32_t p = primes[lane];
        if (p < 3 || p >= NQS_BLOCK || !(p & 1) || shifts[lane] >= p
            || (first[lane] >= p && first[lane] != NQS_NONE)
            || (second[lane] >= p && second[lane] != NQS_NONE)) return 0;
        inverses[lane] = nqs_odd_inverse32(p);
        reciprocals[lane] = (uint32_t)(((UINT64_C(1) << 32) + p - 1) / p);
    }
#if NQS_NEON
    static const uint32_t bits[4] = {1, 2, 4, 8};
    nqs_inverse_reports group = inverse_reports(vld1q_u32(primes),
        vld1q_u32(inverses), vld1q_u32(reciprocals), vld1q_u32(first),
        vld1q_u32(second), vld1q_u32(shifts));
    uint32x4_t selected = inverse_report_selected(&group, vdupq_n_u32(offset));
    return 1 + vaddvq_u32(vandq_u32(selected, vld1q_u32(bits)));
#else
    uint32_t mask = 0;
    for (uint32_t lane = 0; lane < 4; ++lane) {
        uint32_t value = offset + 2 * primes[lane] - shifts[lane];
        if ((first[lane] != NQS_NONE
             && (value - first[lane]) * inverses[lane] < reciprocals[lane])
            || (second[lane] != NQS_NONE
                && (value - second[lane]) * inverses[lane] < reciprocals[lane]))
            mask |= 1U << lane;
    }
    return 1 + mask;
#endif
#else
    return 0;
#endif
}

#if NQS_BATCHED_RESIEVE && NQS_NEON
#ifndef NQS_RESIEVE_QUEUE_CAPACITY
#define NQS_RESIEVE_QUEUE_CAPACITY 64U
#endif
_Static_assert(NQS_RESIEVE_QUEUE_CAPACITY > 0
               && NQS_RESIEVE_QUEUE_CAPACITY <= 64,
               "resieve queue holds between one and 64 records");
_Static_assert(NQS_SPARSE_REPORTS == 64,
               "resieve records reserve six bits for a report ID");

typedef struct {
    uint32_t prime, report, checked;
} nqs_report_cursor;

/* A separate leaf keeps GMP calls out of the producer even when the queue
 * fills. Only positive queries need storage; roots and offsets are independent
 * of deferred valuations. A full queue retains the first unqueried position. */
static __attribute__((noinline)) int queue_report_hits(
    nqs_worker *w, uint32_t block, uint32_t reports, uint32_t audit,
#if NQS_COMPACT_QUERY
    const uint32_t *restrict queries, nqs_report_cursor *cursor,
    uint32_t *restrict pending, uint32_t *length) {
#else
    nqs_report_cursor *cursor, uint32_t *pending, uint32_t *length) {
#endif
    nqs_context *ctx = w->ctx;
    nqs_base *base = &ctx->base;
    uint32_t i = cursor->prime, report = cursor->report;
    uint32_t checked = cursor->checked, used = 0;
    static const uint32_t bits[4] = {1, 2, 4, 8};
#if !NQS_REPORT_INVERSE
    int wide_remainder = NQS_WIDE_DIRECT && w->offset_bits > 17;
    const uint32x4_t none = vdupq_n_u32(NQS_NONE);
#endif
#if NQS_BATCHED_RESIEVE_TRACE
    if (!(batch_resieve_traced & 1)) {
        batch_resieve_traced |= 1;
        fprintf(stderr, "NQS_BATCHED_RESIEVE queries\n");
    }
#endif
    for (; i + 4 <= base->medium; i += 4, report = 0) {
        uint32x4_t primes = vld1q_u32(base->prime + i);
        uint32x4_t shifts = vld1q_u32(
            base->block_shift + (size_t)block * base->count + i);
        uint32x4_t r1 = vld1q_u32(w->poly.root1 + i);
        uint32x4_t r2 = vld1q_u32(w->poly.root2 + i);
#if NQS_REPORT_INVERSE
        nqs_inverse_reports group = inverse_reports(primes,
            vld1q_u32(base->small_inverse + i),
            vld1q_u32(base->reciprocal + i), r1, r2, shifts);
#else
        uint32x4_t inverse = vld1q_u32(base->reciprocal + i);
        r1 = translated_roots(r1, shifts, primes,
                             vmvnq_u32(vceqq_u32(r1, none)), 2 * NQS_BLOCK);
        r2 = translated_roots(r2, shifts, primes,
                             vmvnq_u32(vceqq_u32(r2, none)), 2 * NQS_BLOCK);
#endif
        for (; report < reports; ++report) {
            if (!(checked++ & 15)
                && (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
                    || atomic_load_explicit(&ctx->collection_done,
                                            memory_order_relaxed))) return 2;
#if NQS_COMPACT_QUERY
            uint32x4_t offset = vdupq_n_u32(queries[report]);
#else
            uint32_t j = NQS_SMALL_CREDIT ? w->sparse_offsets[report] : report;
            uint32x4_t offset = vdupq_n_u32(w->candidates[j].offset);
#endif
#if NQS_REPORT_INVERSE
            uint32x4_t selected = inverse_report_selected(&group, offset);
#if NQS_REPORT_INVERSE_TRACE
            if (!report_inverse_traced) {
                report_inverse_traced = 1;
                fprintf(stderr, "NQS_REPORT_INVERSE\n");
            }
#endif
#else
            uint32x4_t residue = report_remainders(offset, inverse, primes,
                                                   wide_remainder);
            uint32x4_t selected = vorrq_u32(vceqq_u32(residue, r1),
                                           vceqq_u32(residue, r2));
#endif
            uint32_t mask = vaddvq_u32(vandq_u32(selected, vld1q_u32(bits)));
            if (!resieve_group(w, 1, audit)) return 2;
            if (!mask) continue;
#if NQS_COMPACT_QUERY
            uint32_t j = NQS_SMALL_CREDIT ? w->sparse_offsets[report] : report;
#endif

            /* Creation bounds the base to 60000 primes. Thus i<60000,
             * mask<16 and j<64 occupy disjoint fields below bit26. */
            pending[used++] = (i << 10) | (mask << 6) | j;
            if (used == NQS_RESIEVE_QUEUE_CAPACITY) {
                ++report;
                if (report == reports) { i += 4; report = 0; }
                goto filled;
            }
        }
    }
filled:
    cursor->prime = i; cursor->report = report; cursor->checked = checked;
    *length = used;
    return 1;
}
#endif

#if NQS_QUAD_REPORT_QUERIES
#if NQS_REPORT_QUAD_TRACE
#include <stdio.h>
#endif
#if NQS_REPORT_INVERSE && NQS_BATCHED_RESIEVE && NQS_COMPACT_QUERY && NQS_NEON
static inline __attribute__((always_inline)) uint32_t report_quad32_masks(
    const nqs_inverse_reports *group, const uint32_t *queries) {
    static const uint32_t bits[4] = {1, 2, 4, 8};
    uint32x4_t offsets = vld1q_u32(queries);
    uint32x4_t a = inverse_report_selected(group, vdupq_laneq_u32(offsets, 0));
    uint32x4_t b = inverse_report_selected(group, vdupq_laneq_u32(offsets, 1));
    uint32x4_t c = inverse_report_selected(group, vdupq_laneq_u32(offsets, 2));
    uint32x4_t d = inverse_report_selected(group, vdupq_laneq_u32(offsets, 3));
    uint32x4_t lanes = vld1q_u32(bits);
    /* All 16 predicate bits occupy distinct positions. Their horizontal
     * sum has no carries and yields four ordered four-prime masks. */
    uint32x4_t combined = vorrq_u32(vandq_u32(a, lanes),
        vandq_u32(b, vshlq_n_u32(lanes, 4)));
    combined = vorrq_u32(combined, vorrq_u32(
        vandq_u32(c, vshlq_n_u32(lanes, 8)),
        vandq_u32(d, vshlq_n_u32(lanes, 12))));
    return vaddvq_u32(combined);
}

static __attribute__((noinline)) int queue_report_quad32(
    nqs_worker *w, uint32_t block, uint32_t reports,
    const uint32_t *restrict queries, nqs_report_cursor *cursor,
    uint32_t *restrict pending, uint32_t *length) {
    nqs_context *ctx = w->ctx;
    nqs_base *base = &ctx->base;
    uint32_t i = cursor->prime, report = cursor->report;
    uint32_t checked = cursor->checked, used = 0;
    static const uint32_t bits[4] = {1, 2, 4, 8};
    for (; i + 4 <= base->medium; i += 4, report = 0) {
        nqs_inverse_reports group = inverse_reports(vld1q_u32(base->prime + i),
            vld1q_u32(base->small_inverse + i), vld1q_u32(base->reciprocal + i),
            vld1q_u32(w->poly.root1 + i), vld1q_u32(w->poly.root2 + i),
            vld1q_u32(base->block_shift + (size_t)block * base->count + i));
        while (report < reports) {
            if (!(checked & 15)
                && (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
                    || atomic_load_explicit(&ctx->collection_done,
                                            memory_order_relaxed))) return 2;
            uint32_t count = 1, masks;
            /* A query emits at most one record. Four free slots prevent an
             * early full queue; a four-query unit never crosses an original
             * 16-query poll, even when the u32 checked count wraps. */
            if (reports - report >= 4 && 16 - (checked & 15) >= 4
                && NQS_RESIEVE_QUEUE_CAPACITY - used >= 4) {
                masks = report_quad32_masks(&group, queries + report);
                count = 4;
#if NQS_REPORT_QUAD_TRACE
                static _Thread_local int traced;
                if (!traced) {
                    traced = 1;
                    fprintf(stderr, "NQS_QUAD_REPORT_QUERIES executed\n");
                }
#endif
#ifdef NQS_REPORT_QUAD_HOOK
                NQS_REPORT_QUAD_HOOK(w, report, 4);
#endif
            } else {
                uint32x4_t selected = inverse_report_selected(
                    &group, vdupq_n_u32(queries[report]));
                masks = vaddvq_u32(vandq_u32(selected, vld1q_u32(bits)));
            }
            checked += count;
            for (uint32_t k = 0; k < count; ++k) {
                uint32_t mask = (masks >> (4 * k)) & 15;
                if (mask) {
                    uint32_t id = NQS_SMALL_CREDIT
                                  ? w->sparse_offsets[report + k] : report + k;
                    pending[used++] = (i << 10) | (mask << 6) | id;
                }
            }
            report += count;
            if (used == NQS_RESIEVE_QUEUE_CAPACITY) {
                if (report == reports) { i += 4; report = 0; }
                goto filled;
            }
        }
    }
filled:
    cursor->prime = i; cursor->report = report; cursor->checked = checked;
    *length = used;
    return 1;
}

static int queue_report_quad_dispatch(
    nqs_worker *w, uint32_t block, uint32_t reports, uint32_t audit,
    const uint32_t *restrict queries, nqs_report_cursor *cursor,
    uint32_t *restrict pending, uint32_t *length) {
    /* Per-query action-sensitive diagnostics retain their original path.
     * The immutable hoisted flag has the same eligibility as production. */
    if (w->global_hits && w->offset_bits == 16
        && !(NQS_HOIST_AUDIT ? audit : w->ctx->debug_audit_recovery))
        return queue_report_quad32(w, block, reports, queries, cursor, pending, length);
    return queue_report_hits(w, block, reports, audit, queries, cursor, pending, length);
}
#endif

#endif

uint32_t nqs_debug_quad_report_masks(const uint32_t *primes,
    const uint32_t *first, const uint32_t *second, const uint32_t *shifts,
    const uint32_t *offsets) {
#if NQS_QUAD_REPORT_QUERIES && NQS_REPORT_INVERSE && NQS_BATCHED_RESIEVE \
    && NQS_COMPACT_QUERY && NQS_NEON
    if (!primes || !first || !second || !shifts || !offsets) return 0;
    uint32_t inverses[4], reciprocals[4];
    for (uint32_t lane = 0; lane < 4; ++lane) {
        uint32_t p = primes[lane];
        if (p < 3 || p >= NQS_BLOCK || !(p & 1) || shifts[lane] >= p
            || (first[lane] >= p && first[lane] != NQS_NONE)
            || (second[lane] >= p && second[lane] != NQS_NONE)
            || offsets[lane] >= 524288) return 0;
        inverses[lane] = nqs_odd_inverse32(p);
        reciprocals[lane] = (uint32_t)(((UINT64_C(1) << 32) + p - 1) / p);
    }
    nqs_inverse_reports group = inverse_reports(vld1q_u32(primes),
        vld1q_u32(inverses), vld1q_u32(reciprocals), vld1q_u32(first),
        vld1q_u32(second), vld1q_u32(shifts));
    return 1 + report_quad32_masks(&group, offsets);
#else
    (void)primes; (void)first; (void)second; (void)shifts; (void)offsets;
    return 0;
#endif
}

/* Sparse global reports are bounded. Test four primes per candidate rather
 * than walking all their progressions and probing membership for every hit.
 * Return2 on cancellation so callers never continue with partial recovery. */
static int recover_reports(nqs_worker *w, uint32_t block) {
    nqs_context *ctx = w->ctx;
    nqs_base *base = &ctx->base;
    /* Admission controls are immutable after start: setters reject a live
     * owner. Retaining this flag avoids repeatedly fetching its shared cache
     * line across exact divisions. Stop flags retain every existing poll. */
    uint32_t audit = NQS_HOIST_AUDIT ? ctx->debug_audit_recovery : 0;
    int wide_remainder = NQS_WIDE_DIRECT && w->offset_bits > 17;
    if (!w->candidate_count) return 1;
#if NQS_BATCHED_RESIEVE && NQS_NEON
    if (w->candidate_count > NQS_SPARSE_REPORTS || base->count > 60000) {
        nqs_fail(ctx, "batched resieve capacity exceeded");
        return 0;
    }
#endif
    uint32_t reports = 0;
    if (NQS_SMALL_CREDIT) {
        /* Every caller supplies at most 64 sparse global reports. Their raw
         * offsets have already been consumed by candidate construction, so
         * reuse that scratch for ordered IDs without moving GMP owners. */
        uint64_t active = w->candidate_count == 64 ? UINT64_MAX
                            : (UINT64_C(1) << w->candidate_count) - 1;
        active &= w->valid_reports;
        while (active) {
            w->sparse_offsets[reports++] = (uint32_t)__builtin_ctzll(active);
            active &= active - 1;
        }
    }
    uint32_t i = base->small, checked = 0;
#if NQS_BATCHED_RESIEVE && NQS_NEON
    uint32_t pending[NQS_RESIEVE_QUEUE_CAPACITY], consumed = 0;
    uint32_t report_count = NQS_SMALL_CREDIT ? reports : w->candidate_count;
#if NQS_COMPACT_QUERY
    /* Offsets and retained credit IDs stay fixed throughout recovery, even
     * while GMP valuations change candidate storage. Keep full-width offsets
     * contiguous across repeated prime groups. These private stack arrays
     * are disjoint; neither aliases the worker or its candidate allocation. */
    uint32_t queries[NQS_SPARSE_REPORTS];
    for (uint32_t report = 0; report < report_count; ++report) {
        uint32_t id = NQS_SMALL_CREDIT ? w->sparse_offsets[report] : report;
        queries[report] = w->candidates[id].offset;
    }
#if NQS_COMPACT_QUERY_TRACE
    if (!compact_query_traced) {
        compact_query_traced = 1;
        fprintf(stderr, "NQS_COMPACT_QUERY\n");
    }
#endif
#endif
    nqs_report_cursor cursor = {i, 0, checked};
    while (cursor.prime + 4 <= base->medium) {
        uint32_t length = 0;
#if NQS_COMPACT_QUERY
#if NQS_QUAD_REPORT_QUERIES && NQS_REPORT_INVERSE
        int status = queue_report_quad_dispatch(w, block, report_count, audit,
                                                queries, &cursor, pending, &length);
#else
        int status = queue_report_hits(w, block, report_count, audit,
                                      queries, &cursor, pending, &length);
#endif
#else
        int status = queue_report_hits(w, block, report_count, audit,
                                      &cursor, pending, &length);
#endif
        if (status != 1) return status;
#ifdef NQS_BATCHED_RESIEVE_BATCH_HOOK
        NQS_BATCHED_RESIEVE_BATCH_HOOK(w, length);
#endif
#if NQS_BATCHED_RESIEVE_TRACE
        if (length && !(batch_resieve_traced & 2)) {
            batch_resieve_traced |= 2;
            fprintf(stderr, "NQS_BATCHED_RESIEVE divisions\n");
        }
#endif
        for (uint32_t record = 0; record < length; ++record) {
            if (!(consumed++ & 15)) {
#ifdef NQS_BATCHED_RESIEVE_DIVISION_HOOK
                NQS_BATCHED_RESIEVE_DIVISION_HOOK(w);
#endif
                /* At most 16 positive queries, each with up to four prime
                 * valuations, separate consumer polls. Query polls remain
                 * every 16 queries. Nothing is published until recovery ends. */
                if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
                    || atomic_load_explicit(&ctx->collection_done,
                                            memory_order_relaxed)) return 2;
            }
            uint32_t hit = pending[record], mask = (hit >> 6) & 15;
#ifdef NQS_BATCHED_RESIEVE_RECORD_HOOK
            NQS_BATCHED_RESIEVE_RECORD_HOOK(hit >> 10, hit & 63, mask);
#endif
            nqs_candidate *c = w->candidates + (hit & 63);
            while (mask) {
                uint32_t lane = (uint32_t)__builtin_ctz(mask);
                if (!divide(w, c, (hit >> 10) + lane)) return 0;
                mask &= mask - 1;
            }
        }
    }
    i = cursor.prime; checked = cursor.checked;
#elif NQS_NEON
    static const uint32_t bits[4] = {1, 2, 4, 8};
#if !NQS_REPORT_INVERSE
    const uint32x4_t none = vdupq_n_u32(NQS_NONE);
#endif
    for (; i + 4 <= base->medium; i += 4) {
        /* Roots and their coordinate translation are shared by every report
         * in this polynomial. Keep each registered group across the batch;
         * only the offset products and rare exact divisions depend on j. */
        uint32x4_t primes = vld1q_u32(base->prime + i);
        uint32x4_t shifts = vld1q_u32(base->block_shift + (size_t)block * base->count + i);
        uint32x4_t r1 = vld1q_u32(w->poly.root1 + i);
        uint32x4_t r2 = vld1q_u32(w->poly.root2 + i);
#if NQS_REPORT_INVERSE
        nqs_inverse_reports group = inverse_reports(primes,
            vld1q_u32(base->small_inverse + i), vld1q_u32(base->reciprocal + i),
            r1, r2, shifts);
#else
        uint32x4_t inverse = vld1q_u32(base->reciprocal + i);
        r1 = translated_roots(r1, shifts, primes, vmvnq_u32(vceqq_u32(r1, none)), 2 * NQS_BLOCK);
        r2 = translated_roots(r2, shifts, primes, vmvnq_u32(vceqq_u32(r2, none)), 2 * NQS_BLOCK);
#endif
        for (uint32_t report = 0;
             report < (NQS_SMALL_CREDIT ? reports : w->candidate_count); ++report) {
            uint32_t j = NQS_SMALL_CREDIT ? w->sparse_offsets[report] : report;
            if (!(checked++ & 15)
                && (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
                    || atomic_load_explicit(&ctx->collection_done, memory_order_relaxed))) return 2;
            nqs_candidate *c = w->candidates + j;
            uint32x4_t offset = vdupq_n_u32(c->offset);
#if NQS_REPORT_INVERSE
            uint32x4_t selected = inverse_report_selected(&group, offset);
#if NQS_REPORT_INVERSE_TRACE
            if (!report_inverse_traced) {
                report_inverse_traced = 1;
                fprintf(stderr, "NQS_REPORT_INVERSE\n");
            }
#endif
#else
            uint32x4_t residue = report_remainders(offset, inverse, primes,
                                                    wide_remainder);
            uint32x4_t selected = vorrq_u32(vceqq_u32(residue, r1), vceqq_u32(residue, r2));
#endif
            uint32_t mask = vaddvq_u32(vandq_u32(selected, vld1q_u32(bits)));
            if (!resieve_group(w, 1, audit)) return 2;
            while (mask) {
                uint32_t lane = (uint32_t)__builtin_ctz(mask);
                if (!divide(w, c, i + lane)) return 0;
                mask &= mask - 1;
            }
        }
    }
#endif
    for (; i < base->medium; ++i) {
        uint32_t p = base->prime[i], inverse = base->reciprocal[i];
        uint32_t r1 = NQS_NONE, r2 = NQS_NONE;
        if (w->poly.root1[i] != NQS_NONE) {
            r1 = first_root(w, i, 0, block);
            r2 = first_root(w, i, 1, block);
        }
        for (uint32_t report = 0;
             report < (NQS_SMALL_CREDIT ? reports : w->candidate_count); ++report) {
            uint32_t j = NQS_SMALL_CREDIT ? w->sparse_offsets[report] : report;
            if (!(checked++ & 63)
                && (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
                    || atomic_load_explicit(&ctx->collection_done, memory_order_relaxed))) return 2;
            nqs_candidate *c = w->candidates + j;
            uint32_t residue = wide_remainder
                ? interval_mod(c->offset, p, inverse)
                : small_mod(c->offset, p, inverse);
            if (!resieve_group(w, 0, audit)) return 2;
            if ((residue == r1 || residue == r2) && !divide(w, c, i)) return 0;
        }
    }
    return 1;
}

int nqs_debug_resieve_counts(nqs_context *ctx, uint64_t *counts, size_t length) {
    if (!ctx || !counts || length != 2 || !ctx->debug_audit_recovery
        || !atomic_load_explicit(&ctx->finished, memory_order_acquire)) return 0;
    counts[0] = atomic_load_explicit(&ctx->resieve_vectors, memory_order_relaxed);
    counts[1] = atomic_load_explicit(&ctx->resieve_scalar, memory_order_relaxed);
    return 1;
}

int nqs_debug_stop_resieve(nqs_context *ctx, uint32_t groups) {
    if (!ctx || !NQS_REPORT_RESIEVE || ctx->config.threads != 1) return 0;
    pthread_mutex_lock(&ctx->mutex);
    int ok = !ctx->started && ctx->debug_audit_recovery
             && !atomic_load_explicit(&ctx->stop, memory_order_relaxed);
    if (ok) ctx->debug_stop_resieve = groups;
    pthread_mutex_unlock(&ctx->mutex);
    return ok;
}

#if NQS_SMALL_INVERSE
static uint32_t small_inverse_mask(const uint32_t *primes, const uint32_t *inverses,
                                    const uint32_t *reciprocals, const uint32_t *first,
                                    const uint32_t *second, const uint32_t *shifts,
                                    uint32_t offset) {
    /* For odd p and 0<=x<2^32, p|x iff (x*p^-1 mod2^32)<=floor((2^32-1)/p).
     * Indeed a selected quotient q has p*q<2^32 and p*q==x modulo2^32,
     * hence equality as integers. For valid canonical roots, x is
     * offset+2p-shift-root, in [2,width+2p), so no coordinate subtraction
     * wraps. Missing root pairs always retain the original GMP valuation. */
#if NQS_NEON
    static const uint32_t bits[4] = {1, 2, 4, 8};
    uint32x4_t p = vld1q_u32(primes), inverse = vld1q_u32(inverses);
    uint32x4_t a = vld1q_u32(first), b = vld1q_u32(second);
    uint32x4_t value = vsubq_u32(vaddq_u32(vdupq_n_u32(offset), vaddq_u32(p, p)),
                                  vld1q_u32(shifts));
    uint32x4_t limit = vsubq_u32(vld1q_u32(reciprocals), vdupq_n_u32(1));
    uint32x4_t selected = vorrq_u32(
        vcleq_u32(vmulq_u32(vsubq_u32(value, a), inverse), limit),
        vcleq_u32(vmulq_u32(vsubq_u32(value, b), inverse), limit));
    uint32x4_t none = vdupq_n_u32(NQS_NONE);
    selected = vorrq_u32(selected, vorrq_u32(vceqq_u32(a, none), vceqq_u32(b, none)));
    return vaddvq_u32(vandq_u32(selected, vld1q_u32(bits)));
#else
    uint32_t mask = 0;
    for (uint32_t lane = 0; lane < 4; ++lane) {
        uint32_t value = offset + 2 * primes[lane] - shifts[lane];
        uint32_t a = (value - first[lane]) * inverses[lane];
        uint32_t b = (value - second[lane]) * inverses[lane];
        if (first[lane] == NQS_NONE || second[lane] == NQS_NONE
            || a < reciprocals[lane] || b < reciprocals[lane]) mask |= 1U << lane;
    }
    return mask;
#endif
}

static int recover_small_inverse(nqs_worker *w, nqs_candidate *c) {
    nqs_base *base = &w->ctx->base;
    if (!divide(w, c, 0)) return 0;
    uint32_t i = 1;
    for (; i + 4 <= base->small; i += 4) {
        uint32_t mask = small_inverse_mask(base->prime + i, base->small_inverse + i,
            base->reciprocal + i, w->poly.root1 + i, w->poly.root2 + i,
            base->block_shift + i, c->offset);
        while (mask) {
            uint32_t lane = (uint32_t)__builtin_ctz(mask);
            if (!divide(w, c, i + lane)) return 0;
            mask &= mask - 1;
        }
    }
    for (; i < base->small; ++i) {
        uint32_t p = base->prime[i], a = w->poly.root1[i], b = w->poly.root2[i];
        uint32_t value = c->offset + 2 * p - base->block_shift[i];
        uint32_t first = (value - a) * base->small_inverse[i];
        uint32_t second = (value - b) * base->small_inverse[i];
        if ((a == NQS_NONE || b == NQS_NONE || first < base->reciprocal[i]
             || second < base->reciprocal[i]) && !divide(w, c, i)) return 0;
    }
    return 1;
}
#endif

uint32_t nqs_debug_small_inverse(const uint32_t *primes, const uint32_t *first,
                                  const uint32_t *second, const uint32_t *shifts,
                                  uint32_t offset) {
    if (!NQS_SMALL_INVERSE || !primes || !first || !second || !shifts
        || offset >= 524288) return 0;
#if NQS_SMALL_INVERSE
    uint32_t inverses[4], reciprocals[4];
    for (uint32_t lane = 0; lane < 4; ++lane) {
        uint32_t p = primes[lane];
        if (p < 3 || p >= 1024 || !(p & 1) || shifts[lane] >= p
            || (first[lane] >= p && first[lane] != NQS_NONE)
            || (second[lane] >= p && second[lane] != NQS_NONE)) return 0;
        inverses[lane] = nqs_odd_inverse32(p);
        reciprocals[lane] = (uint32_t)(((UINT64_C(1) << 32) + p - 1) / p);
    }
    return 1 + small_inverse_mask(primes, inverses, reciprocals, first, second, shifts, offset);
#else
    return 0;
#endif
}

#if NQS_RECOVERY_TIMINGS
static int recover_candidates_body(nqs_worker *w, uint32_t block)
#else
static int recover_candidates(nqs_worker *w, uint32_t block)
#endif
{
    nqs_context *ctx = w->ctx;
    uint32_t list = w->global_hits ? 0 : block;
    nqs_hit *hits = w->hits + (size_t)list * w->hit_stride;
    int credit_filter = NQS_SMALL_CREDIT && w->global_hits && w->sparse;
    if (NQS_SMALL_CREDIT && !credit_filter && ctx->debug_audit_recovery)
        atomic_fetch_add_explicit(&ctx->credit_fallback, w->candidate_count,
                                   memory_order_relaxed);

    for (uint32_t j = 0; j < w->candidate_count; ++j) {
        if (!(j & 63) && atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 1;
        nqs_candidate *c = w->candidates + j;
#if NQS_SMALL_INVERSE
        if (w->global_hits && w->sparse) {
            if (!recover_small_inverse(w, c)) return 0;
        } else
#endif
        {
            for (uint32_t i = 0; i < ctx->base.small || i == 0; ++i)
                if (!divide(w, c, i)) return 0;
        }
        if (!credit_filter)
            for (uint32_t k = 0; k < w->poly.factors; ++k)
                if (!divide(w, c, w->poly.indices[k])) return 0;
    }
    if (credit_filter) {
        int ok = filter_small_credit(w, 1);
        if (ok != 1) return ok == 2;
        uint64_t active = w->candidate_count == 64 ? UINT64_MAX
                            : (UINT64_C(1) << w->candidate_count) - 1;
        if (!(w->valid_reports & active)) return 1;
        for (uint32_t j = 0; j < w->candidate_count; ++j) {
            if (!report_kept(w, j)) continue;
            for (uint32_t k = 0; k < w->poly.factors; ++k)
                if (!divide(w, w->candidates + j, w->poly.indices[k])) return 0;
        }
    }
    if (NQS_REPORT_RESIEVE && w->global_hits && w->sparse) {
        int ok = recover_reports(w, 0);
        if (ok != 1) return ok == 2;
    } else {
        /* Test the shorter prime range only at actual reports. Walking every
         * hit of these primes repeats most of
         * the sieve's memory traffic even when a block has very few reports. */
        for (uint32_t i = ctx->base.small; i < ctx->base.trial; ++i) {
            if (!(i & 63) && atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 1;
            if (w->poly.root1[i] == NQS_NONE) continue;
            uint32_t p = ctx->base.prime[i], inverse = ctx->base.reciprocal[i];
            uint32_t r1 = first_root(w, i, 0, block), r2 = first_root(w, i, 1, block);
            for (uint32_t j = 0; j < w->candidate_count; ++j) {
                if (!report_kept(w, j)) continue;
                uint32_t residue = small_mod(w->candidates[j].offset, p, inverse);
                if ((residue == r1 || residue == r2) && !divide(w, w->candidates + j, i)) return 0;
            }
        }
        /* Global membership spans the interval. A dense fallback deliberately
         * resieves that interval with only its current block's bits set; this
         * avoids a coordinate branch at every sparse large-hit lookup. */
        uint32_t root_block = w->global_hits ? 0 : block;
        uint32_t width = w->global_hits ? w->interval_width : NQS_BLOCK;
        for (uint32_t i = ctx->base.trial; i < ctx->base.medium; ++i) {
            if (w->poly.root1[i] == NQS_NONE) continue;
            uint32_t p = ctx->base.prime[i];
            for (uint32_t which = 0; which < 2; ++which) {
                if (which && w->poly.root2[i] == w->poly.root1[i]) continue;
                for (uint32_t x = first_root(w, i, which, root_block); x < width; x += p) {
                    uint32_t id = report_index(w, x);
                    if (id != NQS_NONE && !divide(w, w->candidates + id, i)) return 0;
                }
            }
        }
    }
    int score_exit = NQS_SCORE_EXIT && w->global_hits && w->sparse
                     && w->direct_groups && ctx->base.score_min_log;
    uint32_t active = score_exit ? prepare_large_scores(w) : 0;
#if NQS_NEON && NQS_SPARSE_HIT_COMPARE && NQS_GROUP_HIT_FILTER
    uint32_t offsets[4] = {NQS_NONE, NQS_NONE, NQS_NONE, NQS_NONE}, reports = 0;
    if (w->global_hits && w->sparse && (!score_exit || (active && active <= 4))) {
        for (uint32_t id = 0; id < w->candidate_count && reports <= 4; ++id) {
            uint32_t offset = w->candidates[id].offset;
            if ((w->report_bits[offset >> 6] >> (offset & 63)) & 1) {
                if (reports < 4) offsets[reports] = offset;
                ++reports;
            }
        }
    }
#endif
#if NQS_RECOVERY_TIMINGS
    recovery_checkpoint(1);
#endif
#if NQS_LARGE_RECOVERY_QUEUE && NQS_NEON && !NQS_GROUP_HIT_FILTER
    /* These queries may run ahead of exact valuations only while the bitmap
     * and offsets stay immutable. Score exits and group-filter paths retain
     * their original coupled traversal and diagnostic observations. */
    if (w->direct_groups && w->global_hits && w->sparse && !score_exit) {
        int status = recover_large_batched(w);
        if (status != 1) return status == 2;
    } else
#endif
    if (w->direct_groups) {
        uint32_t previous = 0;
        uint32_t checked = 0, skipped = 0, compared = 0;
        for (uint32_t g = 0; g < w->direct_groups; ++g) {
            if (!(g & 63) && atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 1;
            if (score_exit && !active) {
                w->score_counts[4] += w->direct_groups - g;
                break;
            }
            uint32_t end = w->group_ends[(size_t)list * w->direct_groups + g];
            uint32_t start = ctx->base.medium + 16 * g;
            if (NQS_GROUP_HIT_FILTER) {
                ++checked;
                /* Exact score exits can only clear bitmap bits. A negative
                 * group has no eligible hit, so skipping it keeps
                 * factor order and multiplicities. At most 256 hits belong
                 * to a group (16 primes, two roots, at most eight hits/root).
                 * The existing group stop site bounds the extra prepass. */
                int keep;
#if NQS_NEON && NQS_SPARSE_HIT_COMPARE && NQS_GROUP_HIT_FILTER
                if (reports && reports <= 4) {
                    ++compared;
                    /* Score pruning only removes these frozen offsets.
                     * Extra positives are safe; zero proves no live hit. */
                    keep = group_matches_offsets(hits + previous, end - previous,
                                                   offsets, w->offset_mask);
                } else
#endif
                    keep = group_has_report(hits + previous, end - previous,
                                              w->report_bits, w->offset_mask);
                if (!keep) {
                    previous = end;
                    ++skipped;
                    continue;
                }
            }
            for (uint32_t j = previous; j < end; ++j) {
                nqs_hit hit = hits[j];
                uint32_t id = report_index(w, hit_offset(w, hit));
                uint32_t prime = start + ((hit >> w->offset_bits) & 15);
                if (id == NQS_NONE) continue;
                nqs_candidate *c = w->candidates + id;
                uint32_t prior = c->count;
                if (!divide(w, c, prime)) return 0;
                if (score_exit && c->count != prior && w->remaining_scores[id] != UINT16_MAX) {
                    uint32_t weight = hit >> 24;
                    if (w->remaining_scores[id] < weight) {
                        /* A future unsupported scoring representation must
                         * keep full recovery, never infer an early exit. */
                        w->remaining_scores[id] = UINT16_MAX;
                        ++w->score_counts[5];
                    } else {
                        w->remaining_scores[id] -= (uint16_t)weight;
                        if (!w->remaining_scores[id]) {
                            w->report_bits[c->offset >> 6] &= ~(UINT64_C(1) << (c->offset & 63));
                            --active;
                            ++w->score_counts[3];
                        }
                    }
                }
            }
            previous = end;
        }
        if (NQS_GROUP_HIT_FILTER && ctx->debug_audit_recovery) {
            atomic_fetch_add_explicit(&ctx->hit_groups_checked, checked, memory_order_relaxed);
            atomic_fetch_add_explicit(&ctx->hit_groups_skipped, skipped, memory_order_relaxed);
            atomic_fetch_add_explicit(&ctx->compared_hit_groups, compared, memory_order_relaxed);
        }
    } else {
        for (uint32_t j = 0; j < w->hit_count[list]; ++j) {
            nqs_hit hit = hits[j];
            uint32_t id = report_index(w, hit_offset(w, hit));
            if (id != NQS_NONE && !divide(w, w->candidates + id, hit_prime(hit))) return 0;
        }
    }

#if NQS_RECOVERY_TIMINGS
    recovery_checkpoint(2);
#endif
    for (uint32_t j = 0; j < w->candidate_count; ++j) {
        if (!report_kept(w, j)) continue;
        if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
            || atomic_load_explicit(&ctx->collection_done, memory_order_relaxed)) return 1;
        nqs_candidate *c = w->candidates + j;
        if (ctx->debug_audit_recovery) {
            int checked = audit_recovered(w, c);
            if (checked != 1) return checked == 2;
        }
        if (!mpz_fits_ulong_p(c->remaining)) {
            atomic_fetch_add_explicit(&ctx->counts.rejected, 1, memory_order_relaxed);
            continue;
        }
        uint64_t remaining = mpz_get_ui(c->remaining), lp1 = 1, lp2 = 1;
        if (remaining == 1) {
            /* Full smooth relation. */
        } else if (remaining <= ctx->large_bound && cofactor_prime(ctx, remaining)) {
            lp2 = remaining;
        } else if (remaining <= ctx->base_square) {
            /* It is prime by complete FB removal, but exceeds the SLP
             * bound. The former DLP primality test could only reject it. */
            if (ctx->debug_audit_recovery)
                atomic_fetch_add_explicit(&ctx->rejected_certified_primes, 1, memory_order_relaxed);
            goto rejected;
#if NQS_DLP_BASE2_REJECT
        } else if (remaining <= ctx->dlp_bound
                   && dlp_composite_candidate(ctx, remaining)) {
#else
        } else if (remaining <= ctx->dlp_bound && !cofactor_prime(ctx, remaining)) {
#endif
#if NQS_GENERATED_WORD_ECM
            lp1 = nqs_split64_workspace(remaining, &w->random, &ctx->stop,
                                         &w->cofactor_workspace);
#else
            lp1 = nqs_split64(remaining, &w->random, &ctx->stop);
#endif
            if (!lp1) goto rejected;
            lp2 = remaining / lp1;
            if (lp1 > ctx->large_bound || lp2 > ctx->large_bound
                || !cofactor_prime(ctx, lp1) || !cofactor_prime(ctx, lp2)) goto rejected;
        } else goto rejected;

        for (uint32_t k = 0; k < w->poly.factors; ++k)
            if (!factor(w, c, w->poly.indices[k], 1)) return 0;
        candidate_u(w, c, block);
        if (!nqs_publish(w, c, lp1, lp2)) return 0;
        continue;
rejected:
        atomic_fetch_add_explicit(&ctx->counts.rejected, 1, memory_order_relaxed);
    }
    return 1;
}

#if NQS_RECOVERY_TIMINGS
static int recover_candidates(nqs_worker *w, uint32_t block) {
    recovery_timing.phase = 0;
    recovery_timing.last = nqs_clock();
    int result = recover_candidates_body(w, block);
    /* Early credit exits and interrupted calls are charged to the current
     * phase too. Never drop their observed cost from the diagnostic totals. */
    recovery_checkpoint(0);
    ++recovery_timing.calls;
    if (atomic_load_explicit(&w->ctx->stop, memory_order_relaxed)
        || atomic_load_explicit(&w->ctx->collection_done, memory_order_relaxed))
        ++recovery_timing.interrupted;
    return result;
}
#endif

static int sieve_block(nqs_worker *w, uint32_t block, int premarked) {
    if (premarked) w->sieve = w->interval + (size_t)block * NQS_BLOCK;
    else mark_medium(w, block);
    if (!scan(w, block)) return 0;
    if (w->ctx->debug_audit_recovery) {
        if (w->global_hits)
            atomic_fetch_add_explicit(&w->ctx->dense_blocks, 1, memory_order_relaxed);
        else
            atomic_fetch_add_explicit(&w->ctx->classic_blocks, 1, memory_order_relaxed);
    }
    return recover_candidates(w, block);
}

int nqs_debug_root_counts(nqs_context *ctx, uint64_t *counts, size_t length) {
    if (!ctx || !counts || length != 2 || !ctx->debug_audit_recovery
        || !atomic_load_explicit(&ctx->finished, memory_order_acquire)) return 0;
    counts[0] = atomic_load_explicit(&ctx->root_vectors, memory_order_relaxed);
    counts[1] = atomic_load_explicit(&ctx->root_scalar, memory_order_relaxed);
    return 1;
}

static int prepare_trajectory_mode(nqs_worker *w, uint64_t family, uint32_t gray,
                                    uint32_t canonical) {
    int ok = nqs_poly_family(w->ctx, &w->poly, family);
    if (ok && canonical) w->poly.defer_large = 0;
    if (ok) ok = prepare_interval(w);
    while (ok && w->poly.gray < gray) {
        ok = nqs_worker_next(w);
        if (ok) ok = prepare_interval(w);
    }
    return ok && !atomic_load_explicit(&w->ctx->stop, memory_order_relaxed)
           && !w->poly.large_pending;
}

static int prepare_trajectory(nqs_worker *w, uint64_t family, uint32_t gray) {
    return prepare_trajectory_mode(w, family, gray, 0);
}

static int interval_root(const nqs_worker *w, uint32_t i) {
    const nqs_base *base = &w->ctx->base;
    return w->interval_roots && i >= base->medium
           && base->large_weights[(i - base->medium) / 16];
}

static uint32_t canonical_root(const nqs_worker *w, uint32_t i, uint32_t root) {
    if (!interval_root(w, i)) return root;
    uint32_t prime = w->ctx->base.prime[i];
    uint32_t shift = w->ctx->base.block_shift[i];
    /* Both residues are below p<=2,000,000; root+p fits u32. */
    return root >= shift ? root - shift : root + prime - shift;
}

int nqs_debug_worker_coordinates(nqs_context *ctx, uint64_t family,
                                  uint32_t gray, uint32_t canonical,
                                  uint32_t *roots, size_t root_count,
                                  uint8_t *relative, size_t relative_count) {
    if (!ctx || ctx->started || !ctx->base.block_shift || canonical > 1
        || atomic_load_explicit(&ctx->stop, memory_order_relaxed)
        || gray >= (1U << 19) || !roots || !relative
        || root_count != (size_t)ctx->base.count * 2
        || relative_count != ctx->base.count
        || ranges_overlap(roots, root_count * sizeof(*roots),
                            relative, relative_count)) return 0;
    nqs_worker w;
    int ok = nqs_worker_init(&w, ctx);
    if (ok) ok = prepare_trajectory_mode(&w, family, gray, canonical);
    if (ok) {
        for (uint32_t i = 0; i < ctx->base.count; ++i) {
            roots[2 * i] = w.poly.root1[i];
            roots[2 * i + 1] = w.poly.root2[i];
            relative[i] = (uint8_t)!!interval_root(&w, i);
        }
    }
    nqs_worker_clear(&w);
    return ok;
}

int nqs_debug_carried_blocks(nqs_context *ctx, const uint64_t *families,
                              const uint32_t *grays, size_t trajectories,
                              const uint32_t *blocks, size_t steps,
                              uint32_t *roots, size_t root_length,
                              uint8_t *scores, size_t score_length,
                              uint64_t *counts, size_t count_length) {
    if (!NQS_CARRIED_MEDIUM || !NQS_NEON || !ctx || ctx->started
        || !ctx->base.block_shift || !families || !grays || !blocks
        || !trajectories || trajectories > 4 || !steps || steps > 16
        || !roots || !scores || !counts || count_length != 2
        || root_length != trajectories * steps * 2 * ctx->base.count
        || score_length != trajectories * steps * NQS_BLOCK
        || atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 0;
    const void *buffers[6] = {families, grays, blocks, roots, scores, counts};
    size_t sizes[6] = {trajectories * sizeof(*families), trajectories * sizeof(*grays),
                       steps * sizeof(*blocks), root_length * sizeof(*roots),
                       score_length, 2 * sizeof(*counts)};
    for (uint32_t i = 0; i < 6; ++i)
        for (uint32_t j = i + 1; j < 6; ++j)
            if (ranges_overlap(buffers[i], sizes[i], buffers[j], sizes[j])) return 0;
    for (size_t i = 0; i < trajectories; ++i)
        if (grays[i] >= (1U << 19)) return 0;
    for (size_t i = 0; i < steps; ++i)
        if (blocks[i] >= 2 * ctx->config.blocks) return 0;

    nqs_worker w;
    uint8_t original[NQS_BLOCK];
    uint64_t groups = 0;
    int ok = nqs_worker_init(&w, ctx);
    if (ok) ok = w.medium_roots != NULL;
    for (size_t t = 0; ok && t < trajectories; ++t) {
        ok = prepare_trajectory(&w, families[t], grays[t]);
        if (!ok) break;
        /* Unused groups get an observable sentinel. Production reads only
         * groups registered for the same polynomial and sequential block. */
        memset(w.medium_roots, 255, (size_t)2 * ctx->base.medium * sizeof(uint16_t));
        for (size_t j = 0; j < steps; ++j) {
            uint32_t block = blocks[j];
            uint8_t *tile = w.interval + (size_t)block * NQS_BLOCK;
            memcpy(original, tile, NQS_BLOCK);
            groups += mark_medium(&w, block) >> 16;
            size_t output = t * steps + j;
            memcpy(scores + output * NQS_BLOCK, tile, NQS_BLOCK);
            /* Restore score bytes only, preserving carried roots and sequence.
             * Repeated blocks therefore have the same independent oracle. */
            memcpy(tile, original, NQS_BLOCK);
            for (uint32_t i = 0; i < ctx->base.count; ++i) {
                size_t at = output * 2 * ctx->base.count + 2 * i;
                roots[at] = roots[at + 1] = NQS_NONE;
                if (i < ctx->base.medium && w.medium_roots[i] != UINT16_MAX) {
                    roots[at] = w.medium_roots[i];
                    roots[at + 1] = w.medium_roots[ctx->base.medium + i];
                }
            }
        }
    }
    if (ok) { counts[0] = groups; counts[1] = w.medium_carried_groups; }
    nqs_worker_clear(&w);
    return ok;
}

int nqs_debug_credit_batch(nqs_context *ctx, uint64_t family, uint32_t gray,
                            uint32_t *offsets, uint64_t *credits, uint32_t *kept,
                            char *values, size_t capacity, size_t value_length,
                            uint32_t *counts, size_t count_length) {
    if (!ctx || ctx->started || ctx->debug_stop_blocks
        || !ctx->base.block_shift || gray >= (1U << 19)
        || !offsets || !credits || !kept || !values || !counts
        || capacity != NQS_SPARSE_REPORTS || value_length != 64 * 384
        || count_length != 2
        || atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 0;
    void *outputs[5] = {offsets, credits, kept, values, counts};
    size_t sizes[5] = {64 * sizeof(uint32_t), 64 * sizeof(uint64_t),
                       64 * sizeof(uint32_t), 64 * 384, 2 * sizeof(uint32_t)};
    for (uint32_t i = 0; i < 5; ++i)
        for (uint32_t j = i + 1; j < 5; ++j)
            if (ranges_overlap(outputs[i], sizes[i], outputs[j], sizes[j])) return 0;
    nqs_worker w;
    uint64_t raw_credit[64];
    int ok = nqs_worker_init(&w, ctx);
    if (ok) ok = w.global_hits;
    if (ok) ok = prepare_trajectory(&w, family, gray);
    if (ok) {
        for (uint32_t block = 0; block < 2 * ctx->config.blocks; ++block)
            mark_medium(&w, block);
        ok = scan_sparse(&w, 0) == 1;
    }
    for (uint32_t j = 0; ok && j < w.candidate_count; ++j) {
        for (uint32_t i = 0; i < ctx->base.small || i == 0; ++i)
            if (!divide(&w, w.candidates + j, i)) { ok = 0; break; }
        if (ok) raw_credit[j] = small_credit(&w, w.candidates + j);
    }
    if (ok) ok = filter_small_credit(&w, 0);
    if (ok == 1) {
        for (uint32_t j = 0; j < w.candidate_count; ++j) {
            if (!report_kept(&w, j)) continue;
            candidate_u(&w, w.candidates + j, 0);
            if (mpz_sizeinbase(w.candidates[j].remaining, 10) + 2 > 192
                || mpz_sizeinbase(w.candidates[j].u, 10) + 2 > 192) { ok = 0; break; }
        }
    }
    if (ok == 1) {
        uint32_t written = 0;
        for (uint32_t j = 0; j < w.candidate_count; ++j) {
            offsets[j] = w.candidates[j].offset;
            credits[j] = raw_credit[j];
            if (!report_kept(&w, j)) continue;
            kept[written] = offsets[j];
            mpz_get_str(values + (size_t)written * 384, 10, w.candidates[j].remaining);
            mpz_get_str(values + (size_t)written * 384 + 192, 10, w.candidates[j].u);
            ++written;
        }
        counts[0] = w.candidate_count; counts[1] = written;
    }
    nqs_worker_clear(&w);
    return ok;
}

int nqs_debug_report_resieve(nqs_context *ctx, uint64_t family, uint32_t gray,
                              uint32_t offset, nqs_factor *factors, size_t capacity,
                              uint32_t *count, char *remaining, size_t length,
                              uint64_t *counts, size_t count_length) {
    if (!ctx || ctx->started || ctx->config.blocks != 1 || ctx->debug_stop_blocks
        || !ctx->base.block_shift || offset >= 2 * NQS_BLOCK
        || gray >= (1U << 19) || !factors || capacity < NQS_MAX_FACTORS
        || !count || !remaining || length < 192 || !counts || count_length != 2
        || atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 0;
    nqs_worker w;
    int ok = nqs_worker_init(&w, ctx);
    if (ok) ok = prepare_trajectory(&w, family, gray);
    if (ok) {
        w.sparse = 1;
        memset(w.report_bits, 0, w.interval_width / 8);
        ok = candidate(&w, offset, (int32_t)offset - (int32_t)NQS_BLOCK)
             && w.candidate_count == 1 && recover_reports(&w, 0) == 1;
    }
    if (ok) {
        nqs_candidate *c = w.candidates;
        memcpy(factors, c->factors, (size_t)c->count * sizeof(nqs_factor));
        *count = c->count;
        mpz_get_str(remaining, 10, c->remaining);
        counts[0] = w.resieve_vectors; counts[1] = w.resieve_scalar;
    }
    nqs_worker_clear(&w);
    return ok;
}

int nqs_debug_report_resieve_wide(nqs_context *ctx, uint64_t family, uint32_t gray,
                              uint32_t offset, nqs_factor *factors, size_t capacity,
                              uint32_t *count, char *remaining, size_t length,
                              uint64_t *counts, size_t count_length) {
    if (!NQS_WIDE_DIRECT || !ctx || ctx->started
        || ctx->config.blocks < 2 || ctx->config.blocks > 4
        || !ctx->base.large_groups || ctx->debug_stop_blocks
        || !ctx->base.block_shift || offset >= 2 * ctx->config.blocks * NQS_BLOCK
        || gray >= (1U << 19)
        || !factors || capacity < NQS_MAX_FACTORS || !count || !remaining
        || length < 192 || !counts || count_length != 2
        || atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 0;
    void *outputs[4] = {factors, count, remaining, counts};
    size_t sizes[4] = {NQS_MAX_FACTORS * sizeof(nqs_factor), sizeof(*count),
                       length, 2 * sizeof(uint64_t)};
    for (uint32_t i = 0; i < 4; ++i)
        for (uint32_t j = i + 1; j < 4; ++j)
            if (ranges_overlap(outputs[i], sizes[i], outputs[j], sizes[j])) return 0;
    nqs_worker w;
    int ok = nqs_worker_init(&w, ctx);
    if (ok) ok = w.global_hits && prepare_trajectory(&w, family, gray);
    if (ok) {
        w.sparse = 1;
        memset(w.report_bits, 0, w.interval_width / 8);
        ok = candidate(&w, offset,
                       (int32_t)offset - (int32_t)(ctx->config.blocks * NQS_BLOCK))
             && w.candidate_count == 1 && recover_reports(&w, 0) == 1;
    }
    if (ok) {
        nqs_candidate *c = w.candidates;
        memcpy(factors, c->factors, (size_t)c->count * sizeof(nqs_factor));
        *count = c->count;
        mpz_get_str(remaining, 10, c->remaining);
        counts[0] = w.resieve_vectors; counts[1] = w.resieve_scalar;
    }
    nqs_worker_clear(&w);
    return ok;
}

int nqs_debug_worker_polynomial(nqs_context *ctx, uint64_t family, uint32_t gray,
                                char *a, char *b, char *c, size_t capacity,
                                uint32_t *roots, size_t root_count,
                                uint32_t *indices, size_t index_capacity,
                                uint32_t *factors, uint64_t *counts, size_t count_length) {
    if (!ctx || ctx->started || !ctx->base.block_shift
        || atomic_load_explicit(&ctx->stop, memory_order_relaxed)
        || !a || !b || !c || capacity < 192 || !roots
        || root_count != (size_t)ctx->base.count * 2
        || !indices || index_capacity != NQS_MAX_A || !factors
        || !counts || count_length != 2 || gray >= (1U << 19)) return 0;
    nqs_worker w;
    int ok = nqs_worker_init(&w, ctx);
    if (ok) ok = prepare_trajectory(&w, family, gray);
    if (ok) {
        mpz_get_str(a, 10, w.poly.a); mpz_get_str(b, 10, w.poly.b); mpz_get_str(c, 10, w.poly.c);
        for (uint32_t i = 0; i < ctx->base.count; ++i) {
            roots[2 * i] = canonical_root(&w, i, w.poly.root1[i]);
            roots[2 * i + 1] = canonical_root(&w, i, w.poly.root2[i]);
        }
        *factors = w.poly.factors;
        memcpy(indices, w.poly.indices, (size_t)w.poly.factors * sizeof(uint32_t));
        counts[0] = w.root_vectors; counts[1] = w.root_scalar;
    }
    nqs_worker_clear(&w);
    return ok;
}

static int debug_sieve_counts(nqs_context *ctx, uint64_t family, uint32_t gray,
                            uint32_t block, uint8_t *scores, size_t length,
                            uint32_t *medium_groups, uint32_t *large_vectors,
                            uint32_t *split_groups) {
    if (!medium_groups || !large_vectors) return 0;
    *medium_groups = *large_vectors = 0;
    if (split_groups) *split_groups = 0;
    if (!ctx || ctx->started || !ctx->base.block_shift
        || atomic_load_explicit(&ctx->stop, memory_order_relaxed)
        || !scores || length != NQS_BLOCK || block >= 2 * ctx->config.blocks
        || gray >= (1U << 19)) return 0;
    nqs_worker w;
    int ok = nqs_worker_init(&w, ctx);
    if (ok) ok = prepare_trajectory(&w, family, gray);
    if (ok && !atomic_load_explicit(&ctx->stop, memory_order_relaxed)) {
        uint32_t groups = mark_medium(&w, block);
        memcpy(scores, w.sieve, NQS_BLOCK);
        *medium_groups = groups & 65535U;
        *large_vectors = w.large_vectors;
        if (split_groups) *split_groups = groups >> 16;
    } else ok = 0;
    int result = ok ? 1 + (int)w.global_hits : 0;
    nqs_worker_clear(&w);
    return result;
}

int nqs_debug_sieve_counts(nqs_context *ctx, uint64_t family, uint32_t gray,
                            uint32_t block, uint8_t *scores, size_t length,
                            uint32_t *medium_groups, uint32_t *large_vectors) {
    return debug_sieve_counts(ctx, family, gray, block, scores, length,
                              medium_groups, large_vectors, NULL);
}

int nqs_debug_sieve_split_counts(nqs_context *ctx, uint64_t family, uint32_t gray,
                            uint32_t block, uint8_t *scores, size_t length,
                            uint32_t *medium_groups, uint32_t *large_vectors,
                            uint32_t *split_groups) {
    if (!split_groups) return 0;
    return debug_sieve_counts(ctx, family, gray, block, scores, length,
                              medium_groups, large_vectors, split_groups);
}

int nqs_debug_sieve_block(nqs_context *ctx, uint64_t family, uint32_t gray,
                           uint32_t block, uint8_t *scores, size_t length) {
    uint32_t medium = 0, large = 0;
    int ok = nqs_debug_sieve_counts(ctx, family, gray, block, scores, length,
                                    &medium, &large);
    return ok ? 1 + (int)medium : 0;
}

static void record_block(nqs_context *ctx) {
    uint64_t completed = atomic_fetch_add_explicit(&ctx->counts.blocks, 1, memory_order_relaxed) + 1;
    atomic_fetch_add_explicit(&ctx->counts.positions, NQS_BLOCK, memory_order_relaxed);
    if (ctx->debug_stop_blocks && completed >= ctx->debug_stop_blocks)
        atomic_store_explicit(&ctx->stop, 1, memory_order_relaxed);
}

int nqs_sieve_polynomial(nqs_worker *w) {
    nqs_context *ctx = w->ctx;
    if (!prepare_interval(w)) return 0;
    if (w->global_hits) {
        for (uint32_t b = 0; b < 2 * ctx->config.blocks; ++b) {
            if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
                || atomic_load_explicit(&ctx->collection_done, memory_order_relaxed)) return 1;
            mark_medium(w, b);
            /* Both global score blocks are now real paid sieve work, even
             * if later recovery stops. Dense fallback never marks them twice. */
            record_block(ctx);
        }
        if (ctx->debug_audit_recovery)
            atomic_fetch_add_explicit(&ctx->global_polynomials, 1, memory_order_relaxed);
#if NQS_RECOVERY_TIMINGS
        uint64_t scan_start = nqs_clock();
#endif
        int sparse = scan_sparse(w, 1);
#if NQS_RECOVERY_TIMINGS
        uint64_t scan_end = nqs_clock();
        if (scan_end >= scan_start) recovery_timing.scan_ns += scan_end - scan_start;
        ++recovery_timing.scans;
#endif
        if (sparse < 0) return 0;
        if (sparse == 2) return 1;
        if (sparse) {
            if (ctx->debug_audit_recovery)
                atomic_fetch_add_explicit(&ctx->sparse_polynomials, 1, memory_order_relaxed);
            return recover_candidates(w, 0);
        }
        for (uint32_t b = 0; b < 2 * ctx->config.blocks; ++b) {
            if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
                || atomic_load_explicit(&ctx->collection_done, memory_order_relaxed)) break;
            if (!sieve_block(w, b, 1)) return 0;
        }
        return 1;
    }
    for (uint32_t b = 0; b < 2 * ctx->config.blocks; ++b) {
        if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
            || atomic_load_explicit(&ctx->collection_done, memory_order_relaxed)) break;
        if (!sieve_block(w, b, 0)) return 0;
        record_block(ctx);
    }
    return 1;
}
