#ifdef __APPLE__
#define _DARWIN_C_SOURCE
#else
#define _POSIX_C_SOURCE 200809L
#endif
#include "team.h"

#include <errno.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "curve.h"
#ifdef REF_WITH_POLYNOMIAL
#include "../polynomial_native/polynomial.h"
#endif

typedef struct {
    ref_team *team;
    ref_batch *batch;
    pthread_t thread;
    unsigned quantum;
    ref_status status;
    ref_progress progress;
    uint64_t charged, charged_polynomial, first_polynomial;
} ref_lane;

struct ref_team {
    pthread_mutex_t mutex;
    pthread_cond_t dispatch, settled;
    unsigned workers, created, pending, millis, peak_workers;
    uint64_t generation, discarded_actions, polynomial_work;
    uint64_t discarded_polynomial;
    bool closing;
    atomic_bool cancelled;
    ref_lane lanes[REF_MAX_WORKERS];
    ref_progress progress;
    ref_status status;
    ref_poll poll;
    void *poll_data;
    ref_curve_source source;
    void *source_data;
    const unsigned char *chart_records;
    size_t chart_width;
    const ref_plan *plan;
#ifdef REF_WITH_POLYNOMIAL
    polynomial_rns_tables *rns_tables;
    ref_translated_source translated_source;
#endif
    mpz_t modulus, factor;
    uint64_t sigmas[REF_MAX_CURVES];
    size_t curve_count, wave_first;
    unsigned wave_count, prepared;
};

static bool has_source(const ref_team *team)
{
#ifdef REF_WITH_POLYNOMIAL
    if (team->translated_source) return true;
#endif
    return team->source != NULL;
}

static void must(int error)
{
    /* A failed synchronization invariant cannot return borrowed state to
     * the caller. Partial creation has a separate checked cleanup path. */
    if (error) {
        abort();
    }
}

/* Persistent pthreads run disjoint curves using one shared immutable
 * plan. A generation publishes private lane outcomes to the owner,
 * which settles the completed assignment prefix in order. */
static void *lane_main(void *argument)
{
    ref_lane *lane = argument;
    ref_team *team = lane->team;
    uint64_t previous = 0;

    must(pthread_mutex_lock(&team->mutex));
    while (!team->closing) {
        while (!team->closing && team->generation == previous) {
            must(pthread_cond_wait(&team->dispatch, &team->mutex));
        }
        if (team->closing) {
            break;
        }

        previous = team->generation;
        unsigned millis = team->millis, quantum = lane->quantum;
        bool prac_grant = team->poll && team->plan->wheel && team->plan->chain_offsets;
        must(pthread_mutex_unlock(&team->mutex));
        if (quantum) {
            lane->status = prac_grant ?
                ref_batch_step_prac_grant(lane->batch, quantum, millis, &lane->progress) :
                ref_batch_step(lane->batch, quantum, millis, &lane->progress);
        }
        must(pthread_mutex_lock(&team->mutex));
        if (!--team->pending) {
            must(pthread_cond_signal(&team->settled));
        }
    }
    must(pthread_mutex_unlock(&team->mutex));
    return NULL;
}

ref_team *ref_team_create(unsigned workers)
{
    if (workers < 2 || workers > REF_MAX_WORKERS) {
        return NULL;
    }
    ref_team *team = calloc(1, sizeof(*team));
    if (!team) {
        return NULL;
    }
    if (pthread_mutex_init(&team->mutex, NULL)) {
        free(team);
        return NULL;
    }
    if (pthread_cond_init(&team->dispatch, NULL)) {
        must(pthread_mutex_destroy(&team->mutex));
        free(team);
        return NULL;
    }
    if (pthread_cond_init(&team->settled, NULL)) {
        must(pthread_cond_destroy(&team->dispatch));
        must(pthread_mutex_destroy(&team->mutex));
        free(team);
        return NULL;
    }

    mpz_inits(team->modulus, team->factor, NULL);
    atomic_init(&team->cancelled, false);
    team->workers = workers;
    team->status = REF_ECM_ERROR;
    for (unsigned i = 0; i < workers; ++i) {
        ref_lane *lane = &team->lanes[i];
        lane->team = team;
        /* The team owns the submitted stream. Each lane borrows one curve
         * at a time, so its batch needs only one sigma slot. */
        lane->batch = ref_batch_create_capacity(1);
        if (!lane->batch || pthread_create(&lane->thread, NULL, lane_main, lane)) {
            ref_team_destroy(team);
            return NULL;
        }
        ++team->created;
    }
    return team;
}

void ref_team_destroy(ref_team *team)
{
    if (!team) {
        return;
    }
    must(pthread_mutex_lock(&team->mutex));
    team->closing = true;
    must(pthread_cond_broadcast(&team->dispatch));
    must(pthread_mutex_unlock(&team->mutex));
    for (unsigned i = 0; i < team->created; ++i) {
        must(pthread_join(team->lanes[i].thread, NULL));
    }
    for (unsigned i = 0; i < team->workers; ++i) {
        ref_batch_destroy(team->lanes[i].batch);
    }
#ifdef REF_WITH_POLYNOMIAL
    polynomial_rns_tables_destroy(team->rns_tables);
#endif
    mpz_clears(team->modulus, team->factor, NULL);
    must(pthread_cond_destroy(&team->settled));
    must(pthread_cond_destroy(&team->dispatch));
    must(pthread_mutex_destroy(&team->mutex));
    free(team);
}

static bool begin_valid(const ref_team *team, const ref_plan *plan,
                        const unsigned char *n, size_t nbytes, size_t count)
{
    return team && team->status != REF_ECM_MORE && plan && n && nbytes &&
        nbytes <= REF_INTEGER_BYTES && n[0] && count && count <= REF_MAX_CURVES &&
        (!plan->wheel || nbytes <= REF_WIDE_INTEGER_BYTES);
}

static int bind_team(ref_team *team, const ref_plan *plan,
                     const unsigned char *n, size_t nbytes, size_t count)
{
    mpz_import(team->modulus, nbytes, 1, 1, 1, 0, n);
    ref_modulus mod = {0};
    if (!ref_point_modulus_init(&mod, team->modulus)) {
        return -1;
    }
#ifdef REF_WITH_POLYNOMIAL
    bool rns = plan->wheel && ref_wide_uses_rns(plan->codec);
    if (rns && !team->rns_tables) {
        team->rns_tables = polynomial_rns_tables_create();
        if (!team->rns_tables) return -1;
    }
#endif
    for (unsigned i = 0; i < team->workers; ++i) {
        ref_lane *lane = &team->lanes[i];
        ref_batch *batch = lane->batch;
        if (ref_batch_reserve_babies(batch, plan)) {
            return -1;
        }
        batch->mod = mod;
#ifdef REF_WITH_POLYNOMIAL
        batch->rns_tables = rns ? team->rns_tables : NULL;
        if (batch->wide && (!plan->wheel || plan->codec != batch->wide_codec ||
                            mpz_cmp(batch->n, team->modulus) != 0)) {
            ref_wide_release(batch);
        }
#endif
        lane->charged_polynomial = ref_batch_wide_work(batch);
        mpz_set(batch->n, team->modulus);
    }
#ifdef REF_WITH_POLYNOMIAL
    if (!rns) {
        polynomial_rns_tables_destroy(team->rns_tables);
        team->rns_tables = NULL;
    }
#endif

    team->curve_count = count;
    team->plan = plan;
    team->source = NULL;
    team->source_data = NULL;
    team->chart_records = NULL;
#ifdef REF_WITH_POLYNOMIAL
    team->translated_source = NULL;
#endif
    team->progress = (ref_progress){0};
    team->status = REF_ECM_MORE;
    team->peak_workers = team->wave_count = 0;
    team->discarded_actions = team->polynomial_work = 0;
    team->discarded_polynomial = 0;
    atomic_store(&team->cancelled, false);
    return 0;
}

int ref_team_begin_bytes(ref_team *team, const ref_plan *plan,
                         const unsigned char *n, size_t nbytes,
                         const uint64_t *sigmas, size_t count)
{
    if (!begin_valid(team, plan, n, nbytes, count) || !sigmas) return -1;
    for (size_t i = 0; i < count; ++i) {
        if (!ref_sigma_valid(plan, sigmas[i])) return -1;
    }
    if (bind_team(team, plan, n, nbytes, count)) return -1;
    memcpy(team->sigmas, sigmas, count * sizeof(*sigmas));
    return 0;
}

int ref_team_begin_source_bytes(ref_team *team, const ref_plan *plan,
    const unsigned char *n, size_t nbytes, ref_curve_source source, void *opaque,
    size_t count)
{
    if (!begin_valid(team, plan, n, nbytes, count) || plan->family != REF_SUYAMA ||
        !source || bind_team(team, plan, n, nbytes, count)) return -1;
    team->source = source;
    team->source_data = opaque;
    return 0;
}

#ifdef REF_WITH_POLYNOMIAL
int ref_team_begin_translated_source_bytes(ref_team *team, const ref_plan *plan,
    const unsigned char *n, size_t nbytes, ref_translated_source source,
    void *opaque, size_t count)
{
    if (!begin_valid(team, plan, n, nbytes, count) || plan->family != REF_SUYAMA ||
        !plan->dickson3 || !source || bind_team(team, plan, n, nbytes, count)) return -1;
    team->translated_source = source;
    team->source_data = opaque;
    return 0;
}
#endif

static const unsigned char *chart_record(const ref_team *team, size_t index)
{
    return team->chart_records + index * (2 + 4 * team->chart_width);
}

static uint64_t chart_sigma(const unsigned char *record, size_t stride)
{
    uint64_t sigma = 0;
    /* Admission has checked that any bytes above the 64-bit word are
     * zero. Small moduli can have a payload shorter than the word. */
    size_t first = stride > 2 + sizeof(sigma) ? stride - sizeof(sigma) : 2;
    for (size_t i = first; i < stride; ++i) {
        sigma = (sigma << 8) | record[i];
    }
    return sigma;
}

/* Import only when the owner reaches the assignment. The model has
 * already been bound to the lane, and the remaining byte selects the
 * field layout or early setup outcome. */
static ref_source_status read_chart(ref_team *team, size_t index, mpz_ptr x,
    mpz_ptr z, mpz_ptr coefficient, mpz_ptr beta, mpz_ptr factor)
{
    const size_t width = team->chart_width;
    const unsigned char *record = chart_record(team, index);
    const unsigned char *values = record + 2;
    const ref_source_status status = record[1];
    if (status == REF_SOURCE_CURVE) {
        mpz_import(x, width, 1, 1, 0, 0, values);
        mpz_import(z, width, 1, 1, 0, 0, values + width);
        mpz_import(coefficient, width, 1, 1, 0, 0, values + 2 * width);
        if (beta) mpz_import(beta, width, 1, 1, 0, 0, values + 3 * width);
    } else if (status == REF_SOURCE_FACTOR) {
        mpz_import(factor, width, 1, 1, 0, 0, values);
        if (mpz_cmp_ui(factor, 1) <= 0 || mpz_cmp(factor, team->modulus) >= 0 ||
            !mpz_divisible_p(team->modulus, factor)) return REF_SOURCE_ERROR;
    }
    return status;
}

static ref_source_status mapped_chart(void *opaque, size_t index, mpz_ptr x,
    mpz_ptr z, mpz_ptr a24, mpz_ptr factor)
{
    return read_chart(opaque, index, x, z, a24, NULL, factor);
}

#ifdef REF_WITH_POLYNOMIAL
static ref_source_status translated_chart(void *opaque, size_t index,
    mpz_ptr x, mpz_ptr z, mpz_ptr alpha, mpz_ptr beta, mpz_ptr factor)
{
    return read_chart(opaque, index, x, z, alpha, beta, factor);
}
#endif

int ref_team_begin_charts_bytes(ref_team *team, const ref_plan *plan,
    const unsigned char *n, size_t nbytes, const unsigned char *records,
    size_t records_bytes, size_t count)
{
    if (!begin_valid(team, plan, n, nbytes, count) || plan->family != REF_SUYAMA ||
        !records || records_bytes != count * (2 + 4 * nbytes)) return -1;
    const size_t stride = 2 + 4 * nbytes;
    bool mapped = false, translated = false;
    for (size_t i = 0; i < count; ++i) {
        const unsigned char *header = records + stride * i;
        if (header[0] > REF_CHART_SUYAMA || header[1] < REF_SOURCE_CURVE ||
            header[1] > REF_SOURCE_SATURATED) return -1;
        if (header[0] == REF_CHART_SUYAMA) {
            if (header[1] != REF_SOURCE_CURVE ||
                !ref_sigma_valid(plan, chart_sigma(header, stride))) return -1;
            for (size_t j = 2; j + sizeof(uint64_t) < stride; ++j) {
                if (header[j]) return -1;
            }
        }
        mapped |= header[0] == REF_CHART_MONTGOMERY;
        translated |= header[0] == REF_CHART_TRANSLATED;
    }
    if (translated) {
#ifdef REF_WITH_POLYNOMIAL
        if (!plan->dickson3) return -1;
#else
        return -1;
#endif
    }
    if (bind_team(team, plan, n, nbytes, count)) return -1;
    team->chart_records = records;
    team->chart_width = nbytes;
    team->source_data = team;
    if (mapped) team->source = mapped_chart;
#ifdef REF_WITH_POLYNOMIAL
    if (translated) team->translated_source = translated_chart;
#endif
    return 0;
}

int ref_team_set_poll(ref_team *team, ref_poll poll, void *opaque)
{
    if (!team || team->status == REF_ECM_MORE) {
        return -1;
    }
    team->poll = poll;
    team->poll_data = opaque;
    return 0;
}

uint64_t ref_team_wide_work(const ref_team *team)
{
    return team ? team->polynomial_work : 0;
}

uint64_t ref_team_rns_table_bytes(const ref_team *team)
{
#ifdef REF_WITH_POLYNOMIAL
    return team ? polynomial_rns_tables_bytes(team->rns_tables) : 0;
#else
    (void)team;
    return 0;
#endif
}

uint64_t ref_team_discarded_wide_work(const ref_team *team)
{
    return team ? team->discarded_polynomial : 0;
}

void ref_team_cancel(ref_team *team)
{
    if (team) {
        atomic_store(&team->cancelled, true);
        for (unsigned i = 0; i < team->workers; ++i) {
            ref_batch_cancel(team->lanes[i].batch);
        }
    }
}

void ref_team_abandon(ref_team *team)
{
    if (team) {
        team->status = REF_ECM_ERROR;
        team->plan = NULL;
        team->source = NULL;
        team->source_data = NULL;
        team->chart_records = NULL;
#ifdef REF_WITH_POLYNOMIAL
        team->translated_source = NULL;
#endif
        for (unsigned i = 0; i < team->workers; ++i) {
            ref_batch_abandon(team->lanes[i].batch);
        }
    }
}

static void start_wave(ref_team *team)
{
    team->wave_first = (size_t)team->progress.completed;
    size_t left = team->curve_count - team->wave_first;
    team->wave_count = left > team->workers ? team->workers : (unsigned)left;
    team->prepared = 0;

    bool supplied = has_source(team);
    for (unsigned i = 0; i < team->wave_count; ++i) {
        ref_lane *lane = &team->lanes[i];
        ref_batch *batch = lane->batch;
        size_t index = team->wave_first + i;
        batch->curve_count = 1;
        batch->plan = team->plan;
        batch->progress = (ref_progress){0};
        batch->source = team->source;
#ifdef REF_WITH_POLYNOMIAL
        batch->translated_source = team->translated_source;
#endif
        batch->source_data = team->source_data;
        batch->source_offset = index;
        batch->phase = supplied ? REF_SETUP_SOURCE : REF_SETUP;
        if (team->chart_records) {
            const unsigned char *record = chart_record(team, index);
            if (record[0] != REF_CHART_MONTGOMERY) batch->source = NULL;
#ifdef REF_WITH_POLYNOMIAL
            if (record[0] != REF_CHART_TRANSLATED) batch->translated_source = NULL;
#endif
            if (record[0] == REF_CHART_SUYAMA) {
                /* Run the same native setup and nonunit checks as a
                 * sigma-only batch, then settle in packet order. */
                batch->sigmas[0] = chart_sigma(record, 2 + 4 * team->chart_width);
                batch->phase = REF_SETUP;
            }
        } else if (!supplied) {
            batch->sigmas[0] = team->sigmas[index];
        }
        batch->two_ready = false;
        atomic_store(&batch->cancelled, false);
        batch->status = lane->status = REF_ECM_MORE;
        lane->progress = (ref_progress){0};
        lane->charged = 0;
        lane->first_polynomial = lane->charged_polynomial;
    }
}

static uint64_t clock_ns(void)
{
    struct timespec now;
    if (clock_gettime(CLOCK_MONOTONIC, &now)) return 0;
    return 1000000000ull * (uint64_t)now.tv_sec + (uint64_t)now.tv_nsec;
}

static unsigned prepare_source(ref_team *team, unsigned actions, unsigned *millis)
{
    uint64_t now = clock_ns();
    const uint64_t deadline = now + 1000000ull * *millis;
    /* Native setup shares the very same action allowance as worker slices.
     * Advance only the next assignment until its result is ready. */
    while (actions && team->prepared < team->wave_count) {
        if (!now) {
            team->status = REF_ECM_ERROR;
            return 0;
        }
        if (atomic_load(&team->cancelled)) {
            team->status = REF_ECM_CANCELLED;
            return 0;
        }
        if (now >= deadline) return 0;
        ref_lane *lane = &team->lanes[team->prepared];
        ref_batch *batch = lane->batch;
        ++batch->progress.actions;
        ref_curve_action(batch);
        lane->status = batch->status;
        lane->progress = batch->progress;
        ++lane->charged;
        ++team->progress.actions;
        --actions;
        if (lane->status < 0) {
            team->status = lane->status;
            return 0;
        }
        if (lane->status || batch->phase != REF_SETUP_SOURCE) {
            ++team->prepared;
            if (lane->status == REF_ECM_FACTOR) team->wave_count = team->prepared;
        }
        now = clock_ns();
    }
    if (!now) {
        team->status = REF_ECM_ERROR;
        return 0;
    }
    if (now >= deadline) return 0;
    *millis = (unsigned)((deadline - now) / 1000000ull);
    return *millis ? actions : 0;
}

static int wait_to_poll(ref_team *team)
{
#ifdef __APPLE__
    const struct timespec interval = {0, 4000000};
    return pthread_cond_timedwait_relative_np(&team->settled, &team->mutex,
                                              &interval);
#else
    struct timespec deadline;
    must(clock_gettime(CLOCK_REALTIME, &deadline));
    deadline.tv_nsec += 4000000;
    if (deadline.tv_nsec >= 1000000000) {
        deadline.tv_nsec -= 1000000000;
        ++deadline.tv_sec;
    }
    return pthread_cond_timedwait(&team->settled, &team->mutex, &deadline);
#endif
}

static void dispatch(ref_team *team, unsigned actions, unsigned millis)
{
    unsigned waiting = 0, eligible = 0;
    for (unsigned i = 0; i < team->wave_count; ++i) {
        if (team->lanes[i].status == REF_ECM_FACTOR) {
            break;
        }
        ++eligible;
        if (team->lanes[i].status == REF_ECM_MORE) {
            ++waiting;
        }
    }
    if (has_source(team) && !waiting) return;
    unsigned remaining = actions;
    for (unsigned i = 0; i < team->workers; ++i) {
        ref_lane *lane = &team->lanes[i];
        lane->quantum = 0;
        if (i < eligible && lane->status == REF_ECM_MORE) {
            lane->quantum = remaining / waiting + (remaining % waiting != 0);
            remaining -= lane->quantum;
            --waiting;
        }
    }
    if (atomic_load(&team->cancelled)) {
        team->status = REF_ECM_CANCELLED;
        return;
    }

    must(pthread_mutex_lock(&team->mutex));
    team->pending = team->workers;
    team->millis = millis;
    ++team->generation;
    must(pthread_cond_broadcast(&team->dispatch));
    while (team->pending) {
        if (!team->poll || !team->plan->wheel || atomic_load(&team->cancelled)) {
            must(pthread_cond_wait(&team->settled, &team->mutex));
            continue;
        }
        int status = wait_to_poll(team);
        if (status == ETIMEDOUT) {
            if (!team->pending) {
                continue;
            }
            /* In-flight lanes see only native atomic cancellation. Run
             * the budget callback on the stepping thread, outside the lock. */
            must(pthread_mutex_unlock(&team->mutex));
            if (team->poll(team->poll_data)) {
                ref_team_cancel(team);
            }
            must(pthread_mutex_lock(&team->mutex));
        } else {
            must(status);
        }
    }
    must(pthread_mutex_unlock(&team->mutex));

    unsigned active = 0;
    for (unsigned i = 0; i < team->wave_count; ++i) {
        ref_lane *lane = &team->lanes[i];
        active += lane->progress.actions > lane->charged;
        team->progress.actions += lane->progress.actions - lane->charged;
        lane->charged = lane->progress.actions;
        if (team->plan->wheel) {
            /* Workers are now parked. No callback reads live polynomial counters. */
            uint64_t wide = ref_batch_wide_work(lane->batch);
            team->polynomial_work += wide - lane->charged_polynomial;
            lane->charged_polynomial = wide;
        }
        if (lane->status == REF_ECM_ERROR || lane->status == REF_ECM_ALLOCATION) {
            team->status = lane->status;
        } else if (lane->status == REF_ECM_CANCELLED &&
                   team->status == REF_ECM_MORE) {
            team->status = REF_ECM_CANCELLED;
        }
    }
    if (active > team->peak_workers) {
        team->peak_workers = active;
    }
}

static void publish_prefix(ref_team *team)
{
    /* Only retire a contiguous prefix, so resume restarts all unconfirmed
     * assignments and multiple successful lanes resolve in stream order. */
    while (team->progress.completed < team->wave_first + team->wave_count) {
        unsigned i = (unsigned)(team->progress.completed - team->wave_first);
        ref_lane *lane = &team->lanes[i];
        if (lane->status == REF_ECM_MORE) {
            return;
        }
        team->progress.saturated += lane->progress.saturated;
        if (lane->status == REF_ECM_FACTOR) {
            if (ref_batch_factor(lane->batch, team->factor)) {
                team->status = REF_ECM_ERROR;
                return;
            }
            team->progress.outcome_curve = team->progress.completed++;
            team->progress.factor_stage = lane->progress.factor_stage;
            for (unsigned later = i + 1; later < team->wave_count; ++later) {
                const ref_lane *discarded = &team->lanes[later];
                team->discarded_actions += discarded->charged;
                team->discarded_polynomial +=
                    discarded->charged_polynomial - discarded->first_polynomial;
            }
            team->status = REF_ECM_FACTOR;
            return;
        }
        ++team->progress.completed;
    }

    team->wave_count = 0;
    if (team->progress.completed == team->curve_count) {
        team->status = REF_ECM_MISS;
    }
}

ref_status ref_team_step(ref_team *team, unsigned actions, unsigned millis,
                         ref_progress *progress)
{
    if (!team || !progress || !actions || !millis || millis > 10) {
        return REF_ECM_ERROR;
    }
    if (team->status == REF_ECM_MORE && atomic_load(&team->cancelled)) {
        team->status = REF_ECM_CANCELLED;
    }
    if (team->status == REF_ECM_MORE) {
        if (!team->wave_count) {
            start_wave(team);
        }
        if (has_source(team) && team->prepared < team->wave_count) {
            actions = prepare_source(team, actions, &millis);
        }
        if (team->status == REF_ECM_MORE && actions) {
            dispatch(team, actions, millis);
        }
        if (team->status == REF_ECM_MORE) {
            if (atomic_load(&team->cancelled)) {
                team->status = REF_ECM_CANCELLED;
            } else if (!has_source(team) || team->prepared == team->wave_count) {
                publish_prefix(team);
            }
        }
    }
    *progress = team->progress;
    return team->status;
}

size_t ref_team_factor_bytes(const ref_team *team,
                             unsigned char out[REF_INTEGER_BYTES])
{
    if (!team || team->status != REF_ECM_FACTOR || !out) {
        return 0;
    }
    size_t count;
    mpz_export(out, &count, 1, 1, 1, 0, team->factor);
    return count;
}

unsigned ref_team_peak_workers(const ref_team *team)
{
    return team ? team->peak_workers : 0;
}

uint64_t ref_team_discarded_actions(const ref_team *team)
{
    return team ? team->discarded_actions : 0;
}
