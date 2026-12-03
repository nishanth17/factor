/* curve-package Suyama-11/GKL auxiliary Jacobian streams. State is private
 * and disposable; pending cached steps publish together, and failed
 * updates retain current. */
#define CURVE_FAMILY_A_CAPACITY (UINT64_C(1) << 32)
#define CURVE_FAMILY_A_REUSE 1u
#define CURVE_FAMILY_A_LAZY 2u
#define CURVE_FAMILY_A_CACHE 4u
#define CURVE_FAMILY_A_NORMALIZE 8u
#define CURVE_FAMILY_A_INVERSE_FIRST 16u

struct curve_family_auxiliary_state {
    mpz_t n, a, b;
    curve_family_point generator, accumulator, current, working, steps[2], pending[2];
    uint64_t offset, step, index, parameter, call_index, call_parameter, scalar;
    unsigned family, flags, configured, active, phase, reason;
    unsigned ready, pending_needed, pending_done, have_current, role, addition;
    long bit;
    unsigned long long multiplies, updates;
};

unsigned ecm_curve_family_auxiliary_abi(void) { return 1; }

static void curve_family_auxiliary_abort(ecm_curve_family_context *context) {
    if (!context || !context->auxiliary) return;
    context->auxiliary->active = 0;
    context->auxiliary->pending_needed = context->auxiliary->pending_done = 0;
}

static int curve_family_auxiliary_active(const ecm_curve_family_context *context) {
    return context && context->auxiliary && context->auxiliary->active;
}

static void curve_family_auxiliary_free(ecm_curve_family_context *context) {
    curve_family_auxiliary_state *state = context->auxiliary;
    if (!state) return;
    mpz_clears(state->n, state->a, state->b, NULL);
    curve_family_point_clear(&state->generator); curve_family_point_clear(&state->accumulator);
    curve_family_point_clear(&state->current); curve_family_point_clear(&state->working);
    for (unsigned i = 0; i < 2; ++i) {
        curve_family_point_clear(state->steps + i); curve_family_point_clear(state->pending + i);
    }
    free(state); context->auxiliary = NULL;
}

/* Reason IDs retain the original Y/X/H/R and batch-denominator precedence.
 * Return 0 unit, 1 proper factor, 2 globally zero, without losing a later
 * proper factor when a batch contains an earlier saturated denominator.
 */
static int curve_family_jacobian_gcd(ecm_curve_family_context *context, mpz_srcptr value,
                             unsigned reason, unsigned *reported) {
    mpz_ptr divisor = context->math.scratch[18];
    mpz_gcd(divisor, value, context->math.arithmetic->n);
    if (!mpz_cmp_ui(divisor, 1)) return 0;
    if (!mpz_cmp(divisor, context->math.arithmetic->n)) return 2;
    mpz_set(context->factor, divisor);
    context->info.status = 3; *reported = reason;
    return 1;
}

static int curve_family_auxiliary_gcd(ecm_curve_family_context *context, mpz_srcptr value, unsigned reason) {
    return curve_family_jacobian_gcd(context, value, reason, &context->auxiliary->reason);
}

static void curve_family_auxiliary_infinity(curve_family_point *point) {
    mpz_set_ui(point->v[0], 1); mpz_set_ui(point->v[1], 1);
    mpz_set_ui(point->v[2], 0); mpz_set_ui(point->v[3], 0);
    point->extended = point->cached_ready = 0;
}

static int curve_family_jacobian_double(ecm_curve_family_context *context, curve_family_point *out,
                                const curve_family_point *point, mpz_srcptr a,
                                unsigned *reason) {
    curve_family_arithmetic *w = &context->math;
    mpz_t *s = w->scratch;
    context->info.work += 32; ++context->info.doubles;
    if (!mpz_sgn(point->v[2])) { curve_family_point_copy(out, point); return 0; }
    int divisor = curve_family_jacobian_gcd(context, point->v[1], 1, reason);
    if (divisor == 1) return 1;
    if (divisor == 2) {
        if (curve_family_jacobian_gcd(context, point->v[0], 2, reason) == 1) return 1;
        curve_family_auxiliary_infinity(out); return 0;
    }
    curve_family_multiply(w, s[0], point->v[1], point->v[1]); /* yy */
    curve_family_multiply(w, s[1], point->v[0], s[0]); curve_family_scale(w, s[1], s[1], 4);
    curve_family_multiply(w, s[2], point->v[2], point->v[2]);
    curve_family_multiply(w, s[2], s[2], s[2]);
    curve_family_multiply(w, s[2], s[2], a);
    curve_family_multiply(w, s[3], point->v[0], point->v[0]); curve_family_scale(w, s[3], s[3], 3);
    curve_family_sum(w, s[3], s[3], s[2]); /* m */
    curve_family_multiply(w, s[20], s[3], s[3]);
    curve_family_scale(w, s[4], s[1], 2); curve_family_difference(w, s[20], s[20], s[4]);
    curve_family_difference(w, s[21], s[1], s[20]); curve_family_multiply(w, s[21], s[21], s[3]);
    curve_family_multiply(w, s[4], s[0], s[0]); curve_family_scale(w, s[4], s[4], 8);
    curve_family_difference(w, s[21], s[21], s[4]);
    curve_family_multiply(w, s[22], point->v[1], point->v[2]); curve_family_scale(w, s[22], s[22], 2);
    curve_family_point_commit(out, s + 20, 0);
    return 0;
}

static int curve_family_jacobian_add(ecm_curve_family_context *context, curve_family_point *out,
                             const curve_family_point *left, const curve_family_point *right,
                             unsigned mixed, unsigned cached, mpz_srcptr a,
                             unsigned *reason) {
    curve_family_arithmetic *w = &context->math;
    mpz_t *s = w->scratch;
    context->info.work += 64; ++context->info.additions;
    if (!mpz_sgn(left->v[2])) { curve_family_point_copy(out, right); return 0; }
    if (!mpz_sgn(right->v[2])) { curve_family_point_copy(out, left); return 0; }
    curve_family_multiply(w, s[0], left->v[2], left->v[2]);
    if (mixed) {
        if (mpz_cmp_ui(right->v[2], 1)) { context->info.status = 6; return 1; }
        mpz_set_ui(s[1], 1); mpz_set_ui(s[2], 1);
    } else if (cached) {
        mpz_set(s[1], right->cached[0]); mpz_set(s[2], right->cached[1]);
    } else {
        curve_family_multiply(w, s[1], right->v[2], right->v[2]);
        curve_family_multiply(w, s[2], right->v[2], s[1]);
    }
    if (mixed) { mpz_set(s[3], left->v[0]); mpz_set(s[5], left->v[1]); }
    else {
        curve_family_multiply(w, s[3], left->v[0], s[1]);
        curve_family_multiply(w, s[5], left->v[1], s[2]);
    }
    curve_family_multiply(w, s[4], right->v[0], s[0]);
    curve_family_multiply(w, s[6], right->v[1], left->v[2]);
    curve_family_multiply(w, s[6], s[6], s[0]);
    curve_family_difference(w, s[7], s[4], s[3]); /* h */
    curve_family_difference(w, s[8], s[6], s[5]); /* r */
    int divisor = curve_family_jacobian_gcd(context, s[7], 3, reason);
    if (divisor == 1) return 1;
    if (divisor == 2) {
        divisor = curve_family_jacobian_gcd(context, s[8], 4, reason);
        if (divisor == 1) return 1;
        if (divisor == 2) return curve_family_jacobian_double(context, out, left, a, reason);
        curve_family_auxiliary_infinity(out); return 0;
    }
    curve_family_multiply(w, s[9], s[7], s[7]);
    curve_family_multiply(w, s[10], s[7], s[9]);
    curve_family_multiply(w, s[11], s[3], s[9]);
    curve_family_multiply(w, s[20], s[8], s[8]);
    curve_family_difference(w, s[20], s[20], s[10]);
    curve_family_scale(w, s[12], s[11], 2); curve_family_difference(w, s[20], s[20], s[12]);
    curve_family_difference(w, s[21], s[11], s[20]); curve_family_multiply(w, s[21], s[21], s[8]);
    curve_family_multiply(w, s[12], s[5], s[10]); curve_family_difference(w, s[21], s[21], s[12]);
    if (mixed) curve_family_multiply(w, s[22], left->v[2], s[7]);
    else {
        curve_family_multiply(w, s[22], left->v[2], right->v[2]);
        curve_family_multiply(w, s[22], s[22], s[7]);
    }
    curve_family_point_commit(out, s + 20, 0);
    return 0;
}

static int curve_family_auxiliary_double(ecm_curve_family_context *context, curve_family_point *out,
                                const curve_family_point *point) {
    return curve_family_jacobian_double(context, out, point, context->auxiliary->a,
                                &context->auxiliary->reason);
}

static int curve_family_auxiliary_add(ecm_curve_family_context *context, curve_family_point *out,
                             const curve_family_point *left, const curve_family_point *right,
                             unsigned mixed, unsigned cached) {
    return curve_family_jacobian_add(context, out, left, right, mixed, cached,
                             context->auxiliary->a, &context->auxiliary->reason);
}

int ecm_curve_family_aux_configure(ecm_curve_family_context *context, ecm_value n, unsigned family,
                         unsigned long long offset, unsigned long long step,
                         unsigned flags) {
    if (!context || context->info.status == 1 || family > 1 || flags & ~31u ||
        !canonical(n, 48) || offset >= CURVE_FAMILY_A_CAPACITY || !step ||
        step >= CURVE_FAMILY_A_CAPACITY || !(step & 1) ||
        ((flags & CURVE_FAMILY_A_NORMALIZE) && !(flags & CURVE_FAMILY_A_REUSE))) return -1;
    if (!context->auxiliary) {
        curve_family_auxiliary_state *state = calloc(1, sizeof(*state));
        if (!state) return -2;
        mpz_inits(state->n, state->a, state->b, NULL);
        curve_family_point_init(&state->generator); curve_family_point_init(&state->accumulator);
        curve_family_point_init(&state->current); curve_family_point_init(&state->working);
        for (unsigned i = 0; i < 2; ++i) {
            curve_family_point_init(state->steps + i); curve_family_point_init(state->pending + i);
        }
        context->auxiliary = state;
    }
    ecm_curve_family_abort(context);
    curve_family_auxiliary_state *state = context->auxiliary;
    state->configured = 0;
    import_value(state->n, n);
    if (mpz_cmp_ui(state->n, 3) < 0 || !mpz_odd_p(state->n)) return -1;
    mpz_set_si(state->a, family ? -756 : -9747);
    mpz_set_ui(state->b, family ? 4320 : 285714);
    mpz_set_ui(state->generator.v[0], family ? 42 : 15);
    mpz_set_ui(state->generator.v[1], family ? 216 : 378);
    mpz_set_ui(state->generator.v[2], 1); mpz_set_ui(state->generator.v[3], 0);
    mpz_mod(state->generator.v[0], state->generator.v[0], state->n);
    mpz_mod(state->generator.v[1], state->generator.v[1], state->n);
    state->family = family; state->flags = flags;
    state->offset = offset; state->step = step;
    state->have_current = state->ready = state->reason = 0;
    state->multiplies = state->updates = 0;
    state->configured = 1;
    return 0;
}

static int curve_family_auxiliary_inputs(const ecm_curve_family_context *context, uint64_t index,
                                uint64_t parameter) {
    if (!context || !context->auxiliary ||
        index >= CURVE_FAMILY_A_CAPACITY || !parameter || parameter > CURVE_FAMILY_A_CAPACITY ||
        ecm_ready(context->math.arithmetic)) return -1;
    const curve_family_auxiliary_state *state = context->auxiliary;
    if (!state->configured || parameter !=
        1 + ((state->offset + state->step * index) & (CURVE_FAMILY_A_CAPACITY - 1))) return -1;
    return 0;
}

static void curve_family_auxiliary_start(ecm_curve_family_context *context, uint64_t index,
                                uint64_t parameter) {
    curve_family_auxiliary_state *state = context->auxiliary;
    mpz_set(context->math.arithmetic->n, state->n);
    state->active = 1; state->reason = 0;
    state->call_index = index; state->call_parameter = parameter;
    state->pending_done = 0;
    state->pending_needed = (state->flags & CURVE_FAMILY_A_REUSE) && !(state->flags & CURVE_FAMILY_A_LAZY)
                            ? 3u & ~state->ready : 0;
    state->phase = state->pending_needed ? 0 : 3;
}

int ecm_curve_family_aux_begin(ecm_curve_family_context *context, unsigned long long index,
                     unsigned long long parameter) {
    if (curve_family_auxiliary_inputs(context, index, parameter) || context->info.status == 1)
        return -1;
    ecm_curve_family_abort(context);
    memset(&context->info, 0, sizeof(context->info));
    context->info.status = 1; context->info.model = context->auxiliary->family;
    context->info.instructions = 256; /* Bounded native arithmetic/preparation actions. */
    context->guard_count = 0;
    atomic_store(&context->cancel, 0);
    mpz_set_ui(context->factor, 0);
    curve_family_auxiliary_start(context, index, parameter);
    return 0;
}

static void curve_family_auxiliary_task(ecm_curve_family_context *context, uint64_t scalar, unsigned role) {
    curve_family_auxiliary_state *state = context->auxiliary;
    state->scalar = scalar; state->role = role; state->addition = 0;
    state->bit = 0;
    for (uint64_t value = scalar >> 1; value; value >>= 1) ++state->bit;
    curve_family_auxiliary_infinity(&state->accumulator);
    ++state->multiplies; state->phase = 1;
}

static int curve_family_auxiliary_finish(ecm_curve_family_context *context) {
    curve_family_auxiliary_state *state = context->auxiliary;
    if (state->flags & CURVE_FAMILY_A_REUSE) {
        curve_family_point_copy(&state->current, &state->working);
        state->index = state->call_index; state->parameter = state->call_parameter;
        state->have_current = 1;
    }
    context->info.status = 2;
    return 1;
}

static int curve_family_auxiliary_normalize(ecm_curve_family_context *context) {
    curve_family_auxiliary_state *state = context->auxiliary;
    curve_family_arithmetic *w = &context->math;
    unsigned saturated = 0, count = 0;
    for (unsigned i = 0; i < 2; ++i) {
        if (!(state->pending_needed & (1u << i))) continue;
        int divisor = curve_family_auxiliary_gcd(context, state->pending[i].v[2], 5);
        if (divisor == 1) return 1;
        saturated |= divisor == 2; ++count;
    }
    if (saturated) { context->info.status = 4; state->reason = 5; return 1; }
    mpz_set_ui(context->product, 1);
    for (unsigned i = 0; i < 2; ++i) {
        if (!(state->pending_needed & (1u << i))) continue;
        mpz_set(context->prefixes[i], context->product);
        curve_family_multiply(w, context->product, context->product, state->pending[i].v[2]);
    }
    context->info.work += 8 * count + mpz_sizeinbase(state->n, 2);
    if (!(state->flags & CURVE_FAMILY_A_INVERSE_FIRST)) {
        if (curve_family_auxiliary_gcd(context, context->product, 6)) {
            context->info.status = 6; return 1;
        }
    }
    if (!mpz_invert(context->reciprocal, context->product, state->n)) {
        context->info.status = 6; return 1;
    }
    for (unsigned i = 2; i-- > 0;) {
        if (!(state->pending_needed & (1u << i))) continue;
        curve_family_point *point = state->pending + i;
        curve_family_multiply(w, w->scratch[17], context->reciprocal, context->prefixes[i]);
        curve_family_multiply(w, context->reciprocal, context->reciprocal, point->v[2]);
        curve_family_multiply(w, w->scratch[0], w->scratch[17], w->scratch[17]);
        curve_family_multiply(w, w->scratch[20], point->v[0], w->scratch[0]);
        curve_family_multiply(w, w->scratch[1], w->scratch[0], w->scratch[17]);
        curve_family_multiply(w, w->scratch[21], point->v[1], w->scratch[1]);
        mpz_set_ui(w->scratch[22], 1);
        curve_family_point_commit(point, w->scratch + 20, 0);
    }
    return 0;
}

static int curve_family_auxiliary_action(ecm_curve_family_context *context) {
    curve_family_auxiliary_state *state = context->auxiliary;
    ++context->info.position;
    if (state->phase == 0) {
        unsigned needed = state->pending_needed & ~state->pending_done;
        if (needed) {
            unsigned role = needed & 1 ? 0 : 1;
            curve_family_auxiliary_task(context, role ? CURVE_FAMILY_A_CAPACITY - state->step : state->step, role);
        } else state->phase = 2;
        return 0;
    }
    if (state->phase == 1) {
        if (!state->addition) {
            if (curve_family_auxiliary_double(context, &state->accumulator, &state->accumulator)) return 1;
            if ((state->scalar >> state->bit) & 1u) { state->addition = 1; return 0; }
        } else {
            if (curve_family_auxiliary_add(context, &state->accumulator, &state->accumulator,
                                   &state->generator, 1, 0)) return 1;
            state->addition = 0;
        }
        if (--state->bit >= 0) return 0;
        if (state->role < 2) {
            curve_family_point *point = state->pending + state->role;
            curve_family_point_copy(point, &state->accumulator);
            if (state->role) { mpz_neg(point->v[1], point->v[1]); curve_family_reduce(&context->math, point->v[1]); }
            state->pending_done |= 1u << state->role;
            state->phase = 0;
            return 0;
        }
        curve_family_point_copy(&state->working, &state->accumulator);
        return curve_family_auxiliary_finish(context);
    }
    if (state->phase == 2) {
        if ((state->flags & CURVE_FAMILY_A_NORMALIZE) && curve_family_auxiliary_normalize(context)) return 1;
        if (state->flags & CURVE_FAMILY_A_CACHE) {
            for (unsigned i = 0; i < 2; ++i) {
                if (!(state->pending_needed & (1u << i))) continue;
                curve_family_point *point = state->pending + i;
                curve_family_multiply(&context->math, point->cached[0], point->v[2], point->v[2]);
                curve_family_multiply(&context->math, point->cached[1], point->v[2], point->cached[0]);
                context->info.work += 2;
            }
        }
        /* No stoppable publication separates members of this pending batch. */
        for (unsigned i = 0; i < 2; ++i) {
            if (!(state->pending_needed & (1u << i))) continue;
            curve_family_point_copy(state->steps + i, state->pending + i);
            if (state->flags & CURVE_FAMILY_A_CACHE) {
                mpz_set(state->steps[i].cached[0], state->pending[i].cached[0]);
                mpz_set(state->steps[i].cached[1], state->pending[i].cached[1]);
                state->steps[i].cached_ready = 1;
            }
        }
        state->ready |= state->pending_needed;
        state->pending_needed = state->pending_done = 0;
        state->phase = 3;
        return 0;
    }
    if (state->phase == 3) {
        if (!(state->flags & CURVE_FAMILY_A_REUSE) || !state->have_current ||
            state->call_index != state->index + 1) {
            curve_family_auxiliary_task(context, state->call_parameter, 2);
            return 0;
        }
        unsigned wrapped = state->parameter + state->step > CURVE_FAMILY_A_CAPACITY;
        if (!(state->ready & (1u << wrapped))) {
            state->pending_needed = 1u << wrapped;
            state->pending_done = 0; state->phase = 0;
            return 0;
        }
        state->phase = 4;
        return 0;
    }
    unsigned wrapped = state->parameter + state->step > CURVE_FAMILY_A_CAPACITY;
    if (curve_family_auxiliary_add(context, &state->working, &state->current,
                           state->steps + wrapped,
                           !!(state->flags & CURVE_FAMILY_A_NORMALIZE),
                           !!(state->flags & CURVE_FAMILY_A_CACHE))) return 1;
    ++state->updates;
    return curve_family_auxiliary_finish(context);
}

int ecm_curve_family_aux_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out) {
    if (!curve_family_auxiliary_active(context) || !out || field > 3) return -1;
    if (field == 3) {
        if (context->info.status != 3) return -1;
        export_value(out->data, &out->size, context->factor);
    } else {
        if (context->info.status != 2) return -1;
        export_value(out->data, &out->size, context->auxiliary->working.v[field]);
    }
    return 0;
}

unsigned long long ecm_curve_family_aux_stat(const ecm_curve_family_context *context, unsigned field) {
    if (!context || !context->auxiliary) return 0;
    const curve_family_auxiliary_state *state = context->auxiliary;
    switch (field) {
        case 0: return state->reason;
        case 1: return state->have_current;
        case 2: return state->index;
        case 3: return state->parameter;
        case 4: return state->ready;
        case 5: return state->multiplies;
        case 6: return state->updates;
        case 7: return state->call_parameter;
        case 8: return state->phase;
        case 9: return state->pending_needed;
        default: return 0;
    }
}
