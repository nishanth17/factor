#define _POSIX_C_SOURCE 200809L
#include "internal.h"
#include <stdlib.h>
#include <string.h>
#include <time.h>
#if NQS_MATRIX_LANCZOS
#include "lanczos/internal.h"
#endif

/* The matrix has constraints as rows and immutable combined relations as
 * columns. Identity lifting keeps every dependency in extraction coordinates.
 * The little-endian representation is an admission boundary, never a Python
 * transformation. The solver copies it before this scratch is released. */
/* Represent each relation as a sparse column of exponent parities.
 * The sign is one more constraint. Keep the original relation order
 * so a dependency mask can directly select its exact records. */
static int parity_columns(const nqs_context *ctx, unsigned char *out, size_t bytes) {
    size_t words = ((size_t)ctx->base.count + 64) / 64;
    if (!out || !ctx->row_count || ctx->row_count > 65536
        || ctx->base.count >= 100001
        || bytes != (size_t)ctx->row_count * words * 8) return 0;
    for (uint32_t j = 0; j < ctx->row_count; ++j) {
        const nqs_row *row = ctx->rows + j;
        if (row->sign > 1) return 0;
        for (uint32_t k = 0; k < row->count; ++k)
            if (row->factors[k].index >= ctx->base.count) return 0;
    }
    memset(out, 0, bytes);
    for (uint32_t j = 0; j < ctx->row_count; ++j) {
        if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 0;
        const nqs_row *row = ctx->rows + j;
        unsigned char *column = out + (size_t)j * words * 8;
        column[0] = (unsigned char)row->sign;
        for (uint32_t k = 0; k < row->count; ++k) {
            uint32_t bit = row->factors[k].index + 1;
            if (row->factors[k].exponent & 1)
                column[bit / 8] ^= (unsigned char)(1u << (bit % 8));
        }
    }
    return 1;
}

int nqs_debug_lanczos_rows(nqs_context *ctx, unsigned char *rows, size_t bytes) {
    if (!ctx || !atomic_load_explicit(&ctx->finished, memory_order_acquire)
        || atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 0;
    return parity_columns(ctx, rows, bytes);
}

int nqs_debug_lanczos_stats(nqs_context *ctx, nqs_lanczos_stats *out) {
    if (!ctx || !out || (ctx->started
        && !atomic_load_explicit(&ctx->finished, memory_order_acquire))) return 0;
    *out = ctx->lanczos;
    out->enabled = NQS_MATRIX_LANCZOS;
    out->table4 = NQS_LANCZOS_TABLE4;
    return 1;
}

uint32_t nqs_debug_lanczos_kernel(nqs_context *ctx) {
    /* Finished-only reads avoid racing the coordinator's step counters.
     * A configured kernel alone does not prove that iteration executed. */
    if (!ctx || !atomic_load_explicit(&ctx->finished, memory_order_acquire)
        || !ctx->lanczos.proof[5] || !ctx->lanczos.proof[2]
        || !ctx->lanczos.proof[3]) return NQS_NONE;
    return NQS_LANCZOS_TABLE8 ? 4 : NQS_LANCZOS_TABLE4;
}

int nqs_debug_lanczos_stop(nqs_context *ctx, uint64_t polls) {
    if (!ctx || ctx->started || !NQS_MATRIX_LANCZOS) return 0;
    ctx->debug_lanczos_stop = polls;
    return 1;
}

int nqs_debug_hold_lanczos(nqs_context *ctx, uint32_t hold) {
    if (!ctx || hold > 1 || !NQS_MATRIX_LANCZOS) return 0;
    pthread_mutex_lock(&ctx->mutex);
    int allowed = !hold || !ctx->started;
    if (allowed) {
        atomic_store_explicit(&ctx->debug_hold_lanczos, hold, memory_order_relaxed);
        pthread_cond_broadcast(&ctx->condition);
    }
    pthread_mutex_unlock(&ctx->mutex);
    return allowed;
}

uint32_t nqs_debug_lanczos_ready(nqs_context *ctx) {
    return ctx && atomic_load_explicit(&ctx->debug_lanczos_ready, memory_order_acquire);
}

int nqs_debug_lanczos_replay(nqs_context *ctx) {
    if (!ctx || !NQS_MATRIX_LANCZOS
        || !atomic_load_explicit(&ctx->finished, memory_order_acquire)
        || atomic_load_explicit(&ctx->stop, memory_order_relaxed)
        || mpz_cmp_ui(ctx->factor, 1) <= 0) return 0;
    mpz_t original;
    mpz_init_set(original, ctx->factor);
    int found = nqs_postprocess_lanczos(ctx);
    int proper = found && mpz_cmp_ui(ctx->factor, 1) > 0
                 && mpz_cmp(ctx->factor, ctx->n) < 0
                 && mpz_divisible_p(ctx->n, ctx->factor);
    int same = mpz_cmp(original, ctx->factor) == 0;
    mpz_swap(original, ctx->factor); mpz_clear(original);
    if (!proper || atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return 0;
    return same ? 1 : 2;
}

#if NQS_MATRIX_LANCZOS
static uint64_t thread_clock(void) {
    struct timespec now;
    if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &now)) return 0;
    return (uint64_t)now.tv_sec * 1000000000 + (uint64_t)now.tv_nsec;
}

static void phase_charge(uint64_t *counter, uint64_t *start) {
    uint64_t now = thread_clock();
    if (now >= *start) *counter += now - *start;
    *start = now;
}

static void diagnostic_hold(nqs_context *ctx) {
    if (!atomic_load_explicit(&ctx->debug_hold_lanczos, memory_order_relaxed)) return;
    pthread_mutex_lock(&ctx->mutex);
    atomic_store_explicit(&ctx->debug_lanczos_ready, 1, memory_order_release);
    while (atomic_load_explicit(&ctx->debug_hold_lanczos, memory_order_relaxed)
           && !atomic_load_explicit(&ctx->stop, memory_order_relaxed)) {
        struct timespec until;
        clock_gettime(CLOCK_REALTIME, &until);
        until.tv_nsec += 100000000;
        until.tv_sec += until.tv_nsec / 1000000000;
        until.tv_nsec %= 1000000000;
        /* Like worker parking, bounded waits also observe failures raised
         * without this mutex; cancellation cannot strand the owner. */
        pthread_cond_timedwait(&ctx->condition, &ctx->mutex, &until);
    }
    atomic_store_explicit(&ctx->debug_lanczos_ready, 0, memory_order_release);
    pthread_mutex_unlock(&ctx->mutex);
}

/* Ordinary polls perform a single native relaxed atomic load. Deterministic
 * stop injection is configured before start; no Python callback enters C. */
static int solver_stop(void *arg) {
    nqs_context *ctx = arg;
    if (ctx->debug_lanczos_stop && !--ctx->debug_lanczos_stop)
        atomic_store_explicit(&ctx->stop, 1, memory_order_relaxed);
    return atomic_load_explicit(&ctx->stop, memory_order_relaxed);
}

static void account(nqs_context *ctx, const lanczos_snapshot *s) {
    if (s->peak_bytes > ctx->lanczos.peak_bytes)
        ctx->lanczos.peak_bytes = s->peak_bytes;
    ctx->lanczos.status = s->status;
    for (unsigned i = 0; i < 8; ++i) ctx->lanczos.proof[i] += s->proof[i];
    for (unsigned i = 0; i < 7; ++i) ctx->lanczos.used[i] += s->used[i];
}
#endif

int nqs_postprocess_lanczos(nqs_context *ctx) {
#if NQS_MATRIX_LANCZOS
    uint32_t m = ctx->base.count + 1, n = ctx->row_count;
    if (!n || n > 65536 || m > 100001 || n <= m) {
        ++ctx->lanczos.ineligible;
        return 0;
    }
    ++ctx->lanczos.runs;
    uint64_t phase_start = thread_clock();
    uint64_t *phase_counter = &ctx->lanczos.register_ns;
    size_t bytes = (size_t)n * ((m + 63) / 64) * 8;
    unsigned char *packed = malloc(bytes);
    uint32_t *map = malloc((size_t)m * sizeof(uint32_t));
    lanczos_context *solver = NULL;
    lanczos_snapshot snapshot = {0};
    int code = LANCZOS_ALLOC, result = 0;
    if (!packed || !map) goto done;
    if (!parity_columns(ctx, packed, bytes)) {
        code = atomic_load_explicit(&ctx->stop, memory_order_relaxed)
               ? LANCZOS_STOP : LANCZOS_INVARIANT;
        goto done;
    }
    ctx->lanczos.packed_bytes += bytes;
    for (uint32_t i = 0; i < m; ++i) map[i] = i;
    lanczos_input input = {.original_rows = m, .original_cols = n,
        .working_rows = m, .working_cols = n, .original = packed,
        .working = packed, .original_bytes = bytes, .working_bytes = bytes,
        .identity_lift = 1, .working_from_bits = 1,
        .constraint_map = map, .map_count = m};
    uint32_t kernel = NQS_LANCZOS_TABLE8 ? 4 : NQS_LANCZOS_TABLE4;
    lanczos_options options = {.right_kernel = kernel, .inner_kernel = kernel};
    uint64_t limits[7] = {UINT64_MAX, UINT64_MAX, UINT64_MAX, UINT64_MAX,
                          4, UINT64_MAX, UINT64_MAX};
    const uint64_t used[7] = {0};
    solver = lanczos_open(&input, &options, 64, ctx->config.seed, 8, limits, used,
                     UINT64_C(1) << 30, solver_stop, ctx, -1, &code, &snapshot);
    free(packed); packed = NULL; free(map); map = NULL;
    if (!solver) { account(ctx, &snapshot); goto done; }
    ctx->lanczos.nnz += solver->original.nnz;
    phase_charge(phase_counter, &phase_start);
    phase_counter = &ctx->lanczos.iterate_ns;
    diagnostic_hold(ctx);
    while (solver->phase != DONE) {
        uint64_t diagonal;
        code = lanczos_step(solver, &diagonal);
        ++ctx->lanczos.steps;
        if (code) break;
    }
    lanczos_snapshot_get(solver, &snapshot);
    account(ctx, &snapshot);
    if (code) goto done;
    phase_charge(phase_counter, &phase_start);
    phase_counter = &ctx->lanczos.extract_ns;
    for (uint32_t i = 0; i < solver->dep_count; ++i) {
        if (solver_stop(ctx)) { code = LANCZOS_STOP; break; }
        ++ctx->lanczos.checked;
        if (nqs_extract(ctx, solver->dependencies + (size_t)i * solver->dep_words,
                         solver->dep_words)) { result = 1; break; }
        if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)) break;
    }
done:
    phase_charge(phase_counter, &phase_start);
    phase_counter = &ctx->lanczos.cleanup_ns;
    lanczos_close(solver); free(packed); free(map);
    phase_charge(phase_counter, &phase_start);
    if (code == LANCZOS_INVALID || code == LANCZOS_INVARIANT) {
        atomic_fetch_add_explicit(&ctx->counts.verification_failures, 1, memory_order_relaxed);
        nqs_fail(ctx, "native Lanczos contract or invariant failed");
    } else if (code == LANCZOS_ALLOC || code == LANCZOS_LIMIT) {
        nqs_fail(ctx, "native Lanczos allocation or finite allowance failed");
    } else if (!result && !atomic_load_explicit(&ctx->stop, memory_order_relaxed)) {
        /* Finite seeded exhaustion or only trivial square congruences may use
         * the retained exact solver. Proof/all spent work remain observable. */
        ++ctx->lanczos.fallbacks;
    }
    return result;
#else
    (void)ctx;
    return 0;
#endif
}
