/* Ordered full-point programs retain actual recovery states between scalars.
 * Each scalar keeps its original full guards, chart and exception boundary.
 */
#define F2_SEQUENCE_MAX 16

struct f2_sequence_state {
    b4_f2_program *programs[F2_SEQUENCE_MAX];
    f2_point safe;
    mpz_t mapped[2], candidate[2];
    size_t offset;
    unsigned count, index, completed, flags, active;
};

unsigned b4_f2_sequence_abi(void) { return 1; }

static int f2_sequence_active(const b4_f2_context *context) {
    return context->sequence && context->sequence->active;
}

static size_t f2_sequence_position(const b4_f2_context *context) {
    return context->info.position + (f2_sequence_active(context)
        ? context->sequence->offset : 0);
}

static void f2_sequence_abort(b4_f2_context *context) {
    f2_sequence_state *state = context->sequence;
    if (!state || !state->active) return;
    for (unsigned i = 0; i < state->count; ++i)
        atomic_fetch_sub(&state->programs[i]->borrowers, 1);
    state->active = state->count = 0;
}

static void f2_sequence_free(b4_f2_context *context) {
    f2_sequence_state *state = context->sequence;
    if (!state) return;
    f2_sequence_abort(context);
    f2_point_clear(&state->safe);
    mpz_clears(state->mapped[0], state->mapped[1],
                  state->candidate[0], state->candidate[1], NULL);
    free(state);
    context->sequence = NULL;
}

int b4_f2_sequence_begin(b4_f2_context *context, b4_f2_program *const *programs,
                            size_t count, b4_value n, b4_value a, b4_value d,
                            const b4_value *point, const b4_value *mapped,
                            unsigned flags) {
    if (!context || !programs || !count || count > F2_SEQUENCE_MAX ||
        !programs[0] || context->info.status == 1) return -1;
    unsigned model = programs[0]->model, maximum = 0;
    if (flags & ~127u || (model && (flags & F2_FINAL)) ||
        (!model && !mapped) || (model && mapped)) return -1;
    for (size_t i = 0; i < count; ++i) {
        b4_f2_program *program = programs[i];
        if (!program || program->model != model ||
            !!(flags & F2_FAST) != program->native_tripling) return -1;
        if (program->slots > maximum) maximum = program->slots;
    }
    if (!model)
        for (unsigned i = 0; i < 2; ++i)
            if (!canonical(mapped[i], 128)) return -1;
    if (!context->sequence) {
        f2_sequence_state *state = calloc(1, sizeof(*state));
        if (!state) return -2;
        f2_point_init(&state->safe);
        mpz_inits(state->mapped[0], state->mapped[1],
                      state->candidate[0], state->candidate[1], NULL);
        context->sequence = state;
    }
    /* Reserve before importing the first base: growth clears old registers. */
    if (f2_points_reserve(context, maximum)) return -2;
    int status = b4_f2_begin(context, programs[0], n, a, d, point,
                               count == 1 ? flags : flags & ~F2_FINAL);
    if (status) return status;
    f2_sequence_state *state = context->sequence;
    state->count = (unsigned)count;
    state->index = state->completed = 0;
    state->offset = 0;
    state->flags = flags;
    state->active = 1;
    for (unsigned i = 0; i < count; ++i) {
        state->programs[i] = programs[i];
        atomic_fetch_add(&programs[i]->borrowers, 1);
    }
    /* Keep the original scale, including before optional affine normalization.
     * Recovery must start from the caller's actual pre-scalar boundary. */
    for (unsigned i = 0; i < (model ? 3u : 4u); ++i)
        import_value(state->safe.v[i], point[i]);
    state->safe.extended = !model;
    state->safe.cached_ready = 0;
    if (model) mpz_set_ui(state->safe.v[3], 0);
    else {
        mpz_srcptr modulus = context->math.arithmetic->n;
        mpz_t *s = context->math.scratch;
        for (unsigned i = 0; i < 2; ++i) {
            import_value(state->mapped[i], mapped[i]);
            if (mpz_cmp(state->mapped[i], modulus) >= 0) return -1;
            ++context->info.work;
            mpz_gcd(s[0], state->mapped[i], modulus);
            if (mpz_cmp_ui(s[0], 1) && (i || mpz_cmp(s[0], modulus)))
                return -1;
        }
        f2_sum(&context->math, s[0], state->safe.v[2], state->safe.v[1]);
        f2_difference(&context->math, s[1], state->safe.v[2], state->safe.v[1]);
        ++context->info.work;
        mpz_gcd(s[4], s[1], modulus);
        if (mpz_cmp_ui(s[4], 1)) return -1;
        f2_multiply(&context->math, s[2], state->mapped[0], s[1]);
        f2_multiply(&context->math, s[3], state->mapped[1], s[0]);
        context->info.work += 4;
        if (mpz_cmp(s[2], s[3])) return -1;
    }
    return 0;
}

static int f2_sequence_action(b4_f2_context *context) {
    f2_sequence_state *state = context->sequence;
    if (!f2_full_action(context)) return 0;
    if (context->info.status != 2 && context->info.status != 8) return 1;
    f2_point *output = context->points + context->program->output;
    if (!context->math.model) {
        if (context->info.status == 8) {
            for (unsigned i = 0; i < 2; ++i)
                mpz_set(state->mapped[i], output->v[i]);
        } else {
            f2_sum(&context->math, state->candidate[0], output->v[2], output->v[1]);
            f2_difference(&context->math, state->candidate[1], output->v[2], output->v[1]);
            context->info.status = 1;
            /* Proper X precedes proper Z; global X zero alone is allowed. */
            if (f2_unit(context, state->candidate[0]) &&
                context->info.status == 3) return 1;
            if (f2_unit(context, state->candidate[1])) return 1;
            for (unsigned i = 0; i < 2; ++i)
                mpz_set(state->mapped[i], state->candidate[i]);
            context->info.status = 2;
        }
    }
    ++state->completed;
    if (context->info.status != 8) f2_point_copy(&state->safe, output);
    if (state->index + 1 == state->count) return 1;

    state->offset += context->info.instructions;
    ++state->index;
    atomic_fetch_sub(&context->program->borrowers, 1);
    context->program = state->programs[state->index];
    atomic_fetch_add(&context->program->borrowers, 1);
    context->info.position = 0;
    context->info.instructions = context->program->size / 8;
    context->info.work += 64 + context->info.instructions + 1;
    context->info.status = 1;
    context->info.output_extended = 0;
    context->flags = state->index + 1 == state->count
        ? state->flags : state->flags & ~F2_FINAL;
    context->normalized = context->mapped = context->guard_count = 0;
    context->math.direct = 0;
    mpz_set_ui(context->factor, 0);
    for (unsigned i = 0; i < context->capacity; ++i)
        context->points[i].cached_ready = 0;
    f2_point_copy(context->points, &state->safe);
    if (f2_full_input(context)) return 1;
    return context->info.status != 1;
}

unsigned long long b4_f2_sequence_stat(const b4_f2_context *context,
                                          unsigned field) {
    if (!context || !f2_sequence_active(context) || field > 3) return 0;
    const f2_sequence_state *state = context->sequence;
    return field == 0 ? state->completed : field == 1 ? state->index + 1 :
           field == 2 ? f2_sequence_position(context) : state->count;
}

int b4_f2_sequence_get(const b4_f2_context *context, unsigned field, b4_atom *out) {
    if (!context || !out || !f2_sequence_active(context) || field > 6 ||
        (context->info.status != 2 && context->info.status != 3 &&
         context->info.status != 4 && context->info.status != 8)) return -1;
    const f2_sequence_state *state = context->sequence;
    if (field == 4) {
        if (context->info.status != 3) return -1;
        export_value(out->data, &out->size, context->factor);
    } else if (field >= 5) {
        if (context->math.model) return -1;
        export_value(out->data, &out->size, state->mapped[field - 5]);
    } else {
        if (context->info.status == 8 || (field == 3 && context->math.model))
            return -1;
        export_value(out->data, &out->size, state->safe.v[field]);
    }
    return 0;
}
