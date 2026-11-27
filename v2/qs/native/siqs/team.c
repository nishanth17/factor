#define _POSIX_C_SOURCE 200809L
#include "internal.h"
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

uint64_t nqs_clock(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) return 0;
    return (uint64_t)t.tv_sec * 1000000000 + (uint64_t)t.tv_nsec;
}

static uint64_t cpu_clock(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t)) return 0;
    return (uint64_t)t.tv_sec * 1000000000 + (uint64_t)t.tv_nsec;
}

void nqs_fail(nqs_context *ctx, const char *message) {
    if (!atomic_exchange(&ctx->failure_claimed, 1)) {
        snprintf(ctx->error, sizeof(ctx->error), "%s", message);
        atomic_store_explicit(&ctx->status, 5, memory_order_release);
    }
    atomic_store_explicit(&ctx->stop, 1, memory_order_relaxed);
    pthread_cond_broadcast(&ctx->condition);
}

static void diagnostic_hold(nqs_context *ctx) {
    if (!atomic_load_explicit(&ctx->debug_hold_workers, memory_order_relaxed)) return;
    pthread_mutex_lock(&ctx->mutex);
    ++ctx->parked_workers;
    pthread_cond_broadcast(&ctx->condition);
    while (atomic_load_explicit(&ctx->debug_hold_workers, memory_order_relaxed)
           && !atomic_load_explicit(&ctx->stop, memory_order_relaxed)) {
        struct timespec until;
        clock_gettime(CLOCK_REALTIME, &until);
        until.tv_nsec += 100000000;
        until.tv_sec += until.tv_nsec / 1000000000;
        until.tv_nsec %= 1000000000;
        /* A bounded wait also observes a failure raised without this mutex;
         * diagnostic parking can never strand a failed computation. */
        pthread_cond_timedwait(&ctx->condition, &ctx->mutex, &until);
    }
    --ctx->parked_workers;
    pthread_mutex_unlock(&ctx->mutex);
}

/* Pthreads claim polynomial families from a shared sequence and
 * retain private root, sieve and candidate buffers across Gray steps. */
static void *worker(void *arg) {
    nqs_context *ctx = arg;
    uint64_t start = cpu_clock();
    nqs_worker w;
    if (!nqs_worker_init(&w, ctx)) {
        nqs_fail(ctx, "native worker allocation failed");
        goto done;
    }
    while (!atomic_load_explicit(&ctx->stop, memory_order_relaxed)
           && !atomic_load_explicit(&ctx->collection_done, memory_order_relaxed)) {
        uint64_t family = atomic_fetch_add_explicit(&ctx->next_family, 1, memory_order_relaxed);
        if (!nqs_poly_family(ctx, &w.poly, family)) {
            if (!atomic_load_explicit(&ctx->stop, memory_order_relaxed))
                nqs_fail(ctx, "finite native A selection failed");
            break;
        }
        w.random ^= family * UINT64_C(0xd1342543de82ef95);
        atomic_fetch_add_explicit(&ctx->counts.families, 1, memory_order_relaxed);
        do {
            if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)
                || atomic_load_explicit(&ctx->collection_done, memory_order_relaxed)) break;
            uint64_t ticket = atomic_fetch_add_explicit(&ctx->polynomial_tickets, 1, memory_order_relaxed);
            if (ticket >= ctx->config.max_polynomials) {
                atomic_store_explicit(&ctx->collection_done, 1, memory_order_relaxed);
                break;
            }
            if (!nqs_sieve_polynomial(&w)) {
                if (!atomic_load_explicit(&ctx->stop, memory_order_relaxed))
                    nqs_fail(ctx, "native sieve/recovery allocation or contract failed");
                break;
            }
            atomic_fetch_add_explicit(&ctx->counts.polynomials, 1, memory_order_relaxed);
        } while (nqs_worker_next(&w));
    }
done:
    diagnostic_hold(ctx);
    if (ctx->debug_audit_recovery) {
        atomic_fetch_add_explicit(&ctx->root_vectors, w.root_vectors, memory_order_relaxed);
        atomic_fetch_add_explicit(&ctx->root_scalar, w.root_scalar, memory_order_relaxed);
        atomic_fetch_add_explicit(&ctx->resieve_vectors, w.resieve_vectors, memory_order_relaxed);
        atomic_fetch_add_explicit(&ctx->resieve_scalar, w.resieve_scalar, memory_order_relaxed);
        if (NQS_SCORE_EXIT)
            for (uint32_t i = 0; i < 6; ++i)
                atomic_fetch_add_explicit(&ctx->score_counts[i], w.score_counts[i], memory_order_relaxed);
    }
    nqs_worker_clear(&w);
    uint64_t end = cpu_clock();
    if (end >= start) atomic_fetch_add_explicit(&ctx->counts.collection_ns, end - start, memory_order_relaxed);
    atomic_fetch_sub_explicit(&ctx->workers_active, 1, memory_order_relaxed);
    return NULL;
}

/* Gather into one verified relation store. Join the collection team
 * before solving so matrix rows and their dependency indices stay fixed. */
static void *coordinate(void *arg) {
    nqs_context *ctx = arg;
    pthread_t threads[64];
    if (mpz_cmp_ui(ctx->factor, 1) > 0) goto finish;
    if (!nqs_graph_init(ctx)) { nqs_fail(ctx, "native relation graph allocation failed"); goto finish; }
    for (;;) {
        uint32_t created = 0;
        atomic_store_explicit(&ctx->collection_done, 0, memory_order_relaxed);
        for (; created < ctx->config.threads; ++created) {
            atomic_fetch_add_explicit(&ctx->workers_active, 1, memory_order_relaxed);
            if (pthread_create(threads + created, NULL, worker, ctx)) {
                atomic_fetch_sub_explicit(&ctx->workers_active, 1, memory_order_relaxed);
                nqs_fail(ctx, "native pthread creation failed");
                break;
            }
        }
        for (uint32_t i = 0; i < created; ++i) pthread_join(threads[i], NULL);
        if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)) break;
        uint64_t start = cpu_clock();
        int factored = nqs_postprocess(ctx);
        uint64_t end = cpu_clock();
        if (end >= start) atomic_fetch_add_explicit(&ctx->counts.postprocess_ns, end - start, memory_order_relaxed);
        if (factored || atomic_load_explicit(&ctx->stop, memory_order_relaxed)) break;
        if (ctx->atom_count >= ctx->config.max_relations
            || atomic_load_explicit(&ctx->polynomial_tickets, memory_order_relaxed) >= ctx->config.max_polynomials)
            break;
        ctx->row_target += ctx->config.row_excess;
        if (ctx->row_target > 65536) break;
    }
finish:
    pthread_mutex_lock(&ctx->mutex);
    if (!atomic_load_explicit(&ctx->failure_claimed, memory_order_relaxed)) {
        unsigned status = 3;
        if (atomic_load_explicit(&ctx->stop, memory_order_relaxed)) status = 4;
        else if (mpz_cmp_ui(ctx->factor, 1) > 0 && mpz_cmp(ctx->factor, ctx->n) < 0
                 && mpz_divisible_p(ctx->n, ctx->factor)) status = 2;
        atomic_store_explicit(&ctx->status, status, memory_order_release);
    }
    atomic_store_explicit(&ctx->finished, 1, memory_order_release);
    pthread_cond_broadcast(&ctx->condition);
    pthread_mutex_unlock(&ctx->mutex);
    return NULL;
}

int nqs_start(nqs_context *ctx) {
    if (!ctx) return 0;
    pthread_mutex_lock(&ctx->mutex);
    if (ctx->started || atomic_load_explicit(&ctx->stop, memory_order_relaxed)) {
        pthread_mutex_unlock(&ctx->mutex);
        return 0;
    }
    atomic_store_explicit(&ctx->status, 1, memory_order_relaxed);
    if (pthread_create(&ctx->coordinator, NULL, coordinate, ctx)) {
        nqs_fail(ctx, "native coordinator creation failed");
        pthread_mutex_unlock(&ctx->mutex);
        return 0;
    }
    ctx->started = 1;
    pthread_mutex_unlock(&ctx->mutex);
    return 1;
}

int nqs_wait(nqs_context *ctx, uint32_t milliseconds) {
    if (!ctx || !ctx->started || milliseconds > 100) return -1;
    struct timespec until;
    if (clock_gettime(CLOCK_REALTIME, &until)) return -1;
    until.tv_nsec += (long)milliseconds * 1000000;
    until.tv_sec += until.tv_nsec / 1000000000;
    until.tv_nsec %= 1000000000;
    pthread_mutex_lock(&ctx->mutex);
    int code = 0;
    while (!atomic_load_explicit(&ctx->finished, memory_order_acquire) && !code)
        code = pthread_cond_timedwait(&ctx->condition, &ctx->mutex, &until);
    int result = atomic_load_explicit(&ctx->finished, memory_order_acquire);
    pthread_mutex_unlock(&ctx->mutex);
    if (code && code != ETIMEDOUT) return -1;
    return result;
}

void nqs_cancel(nqs_context *ctx) {
    if (!ctx) return;
    pthread_mutex_lock(&ctx->mutex);
    atomic_store_explicit(&ctx->stop, 1, memory_order_relaxed);
    pthread_cond_broadcast(&ctx->condition);
    pthread_mutex_unlock(&ctx->mutex);
}

void nqs_snapshot(nqs_context *ctx, nqs_stats *stats) {
    if (!ctx || !stats) return;
    memset(stats, 0, sizeof(*stats));
#define COPY(name) stats->name = atomic_load_explicit(&ctx->counts.name, memory_order_relaxed)
    COPY(families); COPY(polynomials); COPY(blocks); COPY(reports); COPY(positions);
    COPY(full); COPY(slp); COPY(dlp); COPY(rejected); COPY(verification_failures);
    COPY(collection_ns); COPY(postprocess_ns);
#undef COPY
    pthread_mutex_lock(&ctx->mutex);
    stats->relations = ctx->atom_count; stats->cycles = ctx->row_count;
    stats->workers_parked = ctx->parked_workers;
    pthread_mutex_unlock(&ctx->mutex);
    stats->workers_active = atomic_load_explicit(&ctx->workers_active, memory_order_relaxed);
    stats->multiplier = ctx->multiplier; stats->factor_base_size = ctx->base.count;
    stats->pmax = ctx->base.count ? ctx->base.prime[ctx->base.count - 1] : 0;
    stats->threads = ctx->config.threads;
    stats->status = atomic_load_explicit(&ctx->status, memory_order_acquire);
}

int nqs_result(nqs_context *ctx, char *factor, char *cofactor, size_t capacity) {
    if (!ctx || !factor || !cofactor || capacity < 192
        || !atomic_load_explicit(&ctx->finished, memory_order_acquire)
        || atomic_load_explicit(&ctx->status, memory_order_acquire) != 2) return 0;
    mpz_t other, check;
    mpz_inits(other, check, NULL);
    mpz_divexact(other, ctx->n, ctx->factor);
    mpz_mul(check, other, ctx->factor);
    int ok = mpz_cmp(check, ctx->n) == 0 && mpz_cmp_ui(other, 1) > 0;
    if (ok) { mpz_get_str(factor, 10, ctx->factor); mpz_get_str(cofactor, 10, other); }
    mpz_clears(other, check, NULL);
    return ok;
}

uint32_t nqs_certainty(nqs_context *ctx, uint32_t which) {
    if (!ctx || which > 1 || !atomic_load_explicit(&ctx->finished, memory_order_acquire)
        || atomic_load_explicit(&ctx->status, memory_order_acquire) != 2) return 0;
    mpz_t value;
    mpz_init(value);
    if (which) mpz_divexact(value, ctx->n, ctx->factor);
    else mpz_set(value, ctx->factor);
    uint32_t result = 0;
    if (mpz_fits_ulong_p(value)) result = nqs_prime64(mpz_get_ui(value)) ? 2 : 0;
    else result = mpz_probab_prime_p(value, 30) ? 1 : 0;
    mpz_clear(value);
    return result;
}

int nqs_debug_stop_after_blocks(nqs_context *ctx, uint32_t blocks) {
    if (!ctx || ctx->started) return 0;
    ctx->debug_stop_blocks = blocks;
    return 1;
}

int nqs_debug_prime64(uint64_t n) { return nqs_prime64(n); }

uint64_t nqs_debug_split64(nqs_context *ctx, uint64_t n, uint64_t seed) {
    if (!ctx || ctx->started || n < 4 || nqs_prime64(n)) return 0;
    return nqs_split64(n, &seed, &ctx->stop);
}

int nqs_debug_hold_workers(nqs_context *ctx, uint32_t hold) {
    if (!ctx || hold > 1) return 0;
    pthread_mutex_lock(&ctx->mutex);
    int ok = !hold || !ctx->started;
    if (ok) {
        atomic_store_explicit(&ctx->debug_hold_workers, hold, memory_order_relaxed);
        pthread_cond_broadcast(&ctx->condition);
    }
    pthread_mutex_unlock(&ctx->mutex);
    return ok;
}
