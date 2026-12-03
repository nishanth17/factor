#include "internal.h"

/* Save the recurrence vectors alongside its phase and progress.
 * The fixed sparse operator stays bound to the owning solve. */
int lanczos_export(lanczos_context *s, uint64_t *v, uint64_t *p, size_t count,
              uint64_t *deps, size_t dep_words, lanczos_history *history, size_t histories) {
    if (!s || count != ((s->phase == ITERATE || s->phase == RECOVER) ? s->working.n : 0)
        || dep_words != (size_t)s->dep_count * s->dep_words || histories != s->history_count
        || (count && (!v || !p)) || (dep_words && !deps) || (histories && !history)) return LANCZOS_INVALID;
    if (count) { memcpy(v, s->vectors, count * 8); memcpy(p, s->vectors + s->working.n, count * 8); }
    if (dep_words) memcpy(deps, s->dependencies, dep_words * 8);
    if (histories) memcpy(history, s->history, histories * sizeof(lanczos_history));
    return LANCZOS_OK;
}
int lanczos_set_block(lanczos_context *s, const uint64_t *v, const uint64_t *p, size_t n,
                 uint32_t phase, uint32_t terminal) {
    if (!s || n != s->working.n || phase < ITERATE || phase > RECOVER || terminal > 1
        || (n && (!v || !p))) return LANCZOS_INVALID;
    uint64_t mask = lanczos_mask(s->width);
    for (size_t i = 0; i < n; ++i) if ((v[i] | p[i]) & ~mask) return LANCZOS_INVALID;
    if (n) { memcpy(s->vectors, v, n * 8); memcpy(s->vectors + n, p, n * 8); }
    s->phase = phase; s->terminal = terminal; s->rng_position = n;
    return LANCZOS_OK;
}
int lanczos_import(lanczos_context *s, const lanczos_snapshot *meta, const uint64_t *v,
              const uint64_t *p, size_t n, const uint64_t *deps, size_t dep_words,
              const lanczos_history *history, size_t histories) {
    if (!s || !meta || meta->phase > DONE || meta->status > EMPTY || meta->terminal > 1
        || n != ((meta->phase == ITERATE || meta->phase == RECOVER) ? s->working.n : 0)
        || meta->dependencies > s->target || dep_words != meta->dependencies * s->dep_words
        || histories != meta->history_count || histories > 1024 || histories > s->limits[STARTS]
        || meta->iteration > meta->rank_sum || meta->rank_sum > s->working.n
        || meta->rng_position > s->working.n || (n && meta->rng_position != n)
        || (n && (!v || !p)) || (dep_words && !deps) || (histories && !history)) return LANCZOS_INVALID;
    for (unsigned i = 0; i < 7; ++i)
        if (meta->used[i] < s->used[i] || meta->used[i] > s->limits[i]) return LANCZOS_INVALID;
    if (meta->used[STARTS] < histories + (meta->phase == ITERATE || meta->phase == RECOVER)) return LANCZOS_INVALID;
    uint64_t mask = lanczos_mask(s->width);
    for (size_t i = 0; i < n; ++i) if ((v[i] | p[i]) & ~mask) return LANCZOS_INVALID;
    uint64_t iterations = 0;
    for (size_t i = 0; i < histories; ++i) {
        const lanczos_history *h = history + i;
        if (h->start != i || h->iterations > h->rank_sum || h->rank_sum > s->working.n
            || h->rng_position != s->working.n || h->isotropic_terminal > 1
            || h->new_dependencies > s->width * (1 + s->opt.recovery_steps)
            || h->powers > s->opt.recovery_steps || h->repeated > 1
            || (!h->isotropic_terminal && h->powers)
            || (s->opt.recovery_mode && (h->blocks < 1 || h->blocks < h->powers || h->blocks > 1 + h->powers))
            || (h->repeated && (!s->opt.recovery_pruning || !h->powers || h->blocks != h->powers))) return LANCZOS_INVALID;
        iterations += h->iterations;
    }
    if (meta->used[ITERATIONS] < iterations + ((meta->phase == ITERATE || meta->phase == RECOVER) ? meta->iteration : 0)) return LANCZOS_INVALID;
    s->error = 0;
    for (size_t i = 0; i < meta->dependencies; ++i) {
        const uint64_t *dep = deps + i * s->dep_words;
        int any = 0;
        for (unsigned k = 0; k < s->dep_words; ++k) any |= dep[k] != 0;
        if (!any || (s->original.n % 64 && dep[s->dep_words - 1] & ~lanczos_mask(s->original.n % 64))) return LANCZOS_INVALID;
        if (lanczos_verify(s, dep)) return s->error;
    }
    unsigned rank;
    if (lanczos_independent(s, deps, (unsigned)meta->dependencies, s->dep_words, s->merge_masks, &rank)) return s->error;
    if (rank != meta->dependencies) return LANCZOS_INVALID;
    if (lanczos_poll(s)) return s->error;
    if (n) { memcpy(s->vectors, v, n * 8); memcpy(s->vectors + s->working.n, p, n * 8); }
    if (dep_words) memcpy(s->dependencies, deps, dep_words * 8);
    if (histories) memcpy(s->history, history, histories * sizeof(lanczos_history));
    s->phase = (uint32_t)meta->phase; s->status = (uint32_t)meta->status;
    s->terminal = (uint32_t)meta->terminal; s->dep_count = (uint32_t)meta->dependencies;
    s->history_count = histories; s->iteration = meta->iteration; s->rank_sum = meta->rank_sum;
    s->rng_position = meta->rng_position;
    memcpy(s->used, meta->used, sizeof(s->used)); memcpy(s->proof, meta->proof, sizeof(s->proof));
    return LANCZOS_OK;
}
