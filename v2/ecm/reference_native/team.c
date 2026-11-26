#include "team.h"

#include <pthread.h>
#include <stdlib.h>
#include <string.h>

#include "curve.h"

typedef struct {
    ref_team *team;
    ref_batch *batch;
    pthread_t thread;
    unsigned quantum;
    ref_status status;
    ref_progress progress;
    uint64_t charged;
} ref_lane;

struct ref_team {
    pthread_mutex_t mutex;
    pthread_cond_t dispatch, settled;
    unsigned workers, created, pending, millis, peak_workers;
    uint64_t generation, discarded_actions;
    bool closing;
    atomic_bool cancelled;
    ref_lane lanes[REF_MAX_WORKERS];
    ref_progress progress;
    ref_status status;
    const ref_plan *plan;
    mpz_t modulus, factor;
    uint64_t sigmas[REF_MAX_CURVES];
    size_t curve_count, wave_first;
    unsigned wave_count;
};

static void must(int error)
{
    /* A failed synchronization invariant cannot return borrowed state to
     * the caller. Partial creation has a separate checked cleanup path. */
    if (error) {
        abort();
    }
}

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
        must(pthread_mutex_unlock(&team->mutex));
        if (quantum) {
            lane->status = ref_batch_step(lane->batch, quantum, millis,
                                          &lane->progress);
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
    mpz_clears(team->modulus, team->factor, NULL);
    must(pthread_cond_destroy(&team->settled));
    must(pthread_cond_destroy(&team->dispatch));
    must(pthread_mutex_destroy(&team->mutex));
    free(team);
}

int ref_team_begin_bytes(ref_team *team, const ref_plan *plan,
                         const unsigned char *n, size_t nbytes,
                         const uint64_t *sigmas, size_t count)
{
    if (!team || team->status == REF_ECM_MORE || !plan || plan->wheel ||
        !n || nbytes == 0 || nbytes > REF_INTEGER_BYTES || !n[0] ||
        !sigmas || count == 0 || count > REF_MAX_CURVES) {
        return -1;
    }
    for (size_t i = 0; i < count; ++i) {
        if (!ref_sigma_valid(plan, sigmas[i])) {
            return -1;
        }
    }

    mpz_import(team->modulus, nbytes, 1, 1, 1, 0, n);
    ref_modulus mod = {0};
    if (!ref_modulus_init(&mod, team->modulus)) {
        return -1;
    }
    for (unsigned i = 0; i < team->workers; ++i) {
        ref_batch *batch = team->lanes[i].batch;
        if (ref_batch_reserve_babies(batch, plan)) {
            return -1;
        }
        batch->mod = mod;
        mpz_set(batch->n, team->modulus);
    }

    memcpy(team->sigmas, sigmas, count * sizeof(*sigmas));
    team->curve_count = count;
    team->plan = plan;
    team->progress = (ref_progress){0};
    team->status = REF_ECM_MORE;
    team->peak_workers = team->wave_count = 0;
    team->discarded_actions = 0;
    atomic_store(&team->cancelled, false);
    return 0;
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

    for (unsigned i = 0; i < team->wave_count; ++i) {
        ref_lane *lane = &team->lanes[i];
        ref_batch *batch = lane->batch;
        batch->sigmas[0] = team->sigmas[team->wave_first + i];
        batch->curve_count = 1;
        batch->plan = team->plan;
        batch->progress = (ref_progress){0};
        batch->phase = REF_SETUP;
        batch->two_ready = false;
        atomic_store(&batch->cancelled, false);
        batch->status = lane->status = REF_ECM_MORE;
        lane->progress = (ref_progress){0};
        lane->charged = 0;
    }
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
        must(pthread_cond_wait(&team->settled, &team->mutex));
    }
    must(pthread_mutex_unlock(&team->mutex));

    unsigned active = 0;
    for (unsigned i = 0; i < team->wave_count; ++i) {
        ref_lane *lane = &team->lanes[i];
        active += lane->progress.actions > lane->charged;
        team->progress.actions += lane->progress.actions - lane->charged;
        lane->charged = lane->progress.actions;
        if (lane->status == REF_ECM_ERROR) {
            team->status = REF_ECM_ERROR;
        } else if (lane->status == REF_ECM_CANCELLED &&
                   team->status != REF_ECM_ERROR) {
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
                team->discarded_actions += team->lanes[later].charged;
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
        dispatch(team, actions, millis);
        if (team->status == REF_ECM_MORE) {
            if (atomic_load(&team->cancelled)) {
                team->status = REF_ECM_CANCELLED;
            } else {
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
