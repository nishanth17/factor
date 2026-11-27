/* Independent short-Weierstrass Hessian replay, preserving inverse order. */
struct f2_recovery_state {
    f2_point source, generator, accumulator, result;
    mpz_t tn, td, d, mu, aa, bb, value[16];
    uint64_t scalar, catalogue_a;
    long bit;
    unsigned active, phase, addition, reason;
};

unsigned b4_f2_recovery_abi(void) { return 1; }

static int f2_recovery_active(const b4_f2_context *context) {
    return context && context->recovery && context->recovery->active;
}

static void f2_recovery_abort(b4_f2_context *context) {
    if (context && context->recovery) context->recovery->active = 0;
}

static void f2_recovery_free(b4_f2_context *context) {
    f2_recovery_state *state = context->recovery;
    if (!state) return;
    f2_point_clear(&state->source); f2_point_clear(&state->generator);
    f2_point_clear(&state->accumulator); f2_point_clear(&state->result);
    mpz_clears(state->tn, state->td, state->d, state->mu, state->aa, state->bb, NULL);
    for (unsigned i = 0; i < 16; ++i) mpz_clear(state->value[i]);
    free(state); context->recovery = NULL;
}

static int f2_recovery_allocate(b4_f2_context *context) {
    if (context->recovery) return 0;
    f2_recovery_state *state = calloc(1, sizeof(*state));
    if (!state) return -2;
    f2_point_init(&state->source); f2_point_init(&state->generator);
    f2_point_init(&state->accumulator); f2_point_init(&state->result);
    mpz_inits(state->tn, state->td, state->d, state->mu, state->aa, state->bb, NULL);
    for (unsigned i = 0; i < 16; ++i) mpz_init(state->value[i]);
    context->recovery = state;
    return 0;
}

int b4_f2_recovery_begin(b4_f2_context *context, b4_value n,
                            b4_value tn, b4_value td, b4_value d,
                            const b4_value *point, unsigned long long scalar,
                            unsigned long long catalogue_a) {
    if (!context || !point || context->info.status == 1 ||
        b4_ready(context->math.arithmetic) || !canonical(n, 128) ||
        !canonical(tn, 8) || !canonical(td, 8) || !canonical(d, 8)) return -1;
    for (unsigned i = 0; i < 3; ++i) if (!canonical(point[i], 128)) return -1;
    if (f2_recovery_allocate(context)) return -2;
    b4_f2_abort(context);
    f2_recovery_state *state = context->recovery;
    b4_context *parent = context->math.arithmetic;
    import_value(parent->n, n);
    parent->modulus_size = parent->a24_size = 0;
    if (mpz_cmp_ui(parent->n, 3) < 0 || !mpz_odd_p(parent->n)) return -1;
    import_value(state->tn, tn); import_value(state->td, td); import_value(state->d, d);
    for (unsigned i = 0; i < 3; ++i) {
        import_value(state->source.v[i], point[i]);
        if (mpz_cmp(state->source.v[i], parent->n) >= 0) return -1;
    }
    state->scalar = scalar; state->catalogue_a = catalogue_a;
    state->active = 1; state->phase = state->addition = state->reason = 0;
    memset(&context->info, 0, sizeof(context->info));
    context->info.status = 1; context->info.model = 9;
    mpz_set_ui(context->factor, 0); atomic_store(&context->cancel, 0);
    return 0;
}

static int f2_recovery_inverse(b4_f2_context *context, mpz_ptr out,
                                 mpz_srcptr value, unsigned reason) {
    if (f2_unit(context, value)) {
        context->recovery->reason = reason; return 1;
    }
    context->info.work += mpz_sizeinbase(context->math.arithmetic->n, 2);
    if (!mpz_invert(out, value, context->math.arithmetic->n)) {
        context->info.status = 6; return 1;
    }
    return 0;
}

static int f2_recovery_identity(b4_f2_context *context) {
    f2_recovery_state *state = context->recovery;
    mpz_set_ui(state->result.v[0], 0);
    mpz_sub_ui(state->result.v[1], context->math.arithmetic->n, 1);
    mpz_set_ui(state->result.v[2], 1);
    context->info.status = 2;
    return 1;
}

static int f2_recovery_action(b4_f2_context *context) {
    f2_recovery_state *state = context->recovery;
    f2_arithmetic *w = &context->math;
    mpz_t *v = state->value, *s = w->scratch;
    ++context->info.position;
    if (state->phase == 0) {
        f2_sum(w, s[0], state->source.v[1], state->source.v[2]);
        if (!mpz_sgn(state->source.v[0]) && !mpz_sgn(s[0]))
            return f2_recovery_identity(context);
        if (state->catalogue_a != 4096) { context->info.status = 7; return 1; }
        if (f2_recovery_inverse(context, v[0], state->td, 5)) return 1;
        f2_multiply(w, v[0], v[0], state->tn); /* t */
        state->phase = 1;
    } else if (state->phase == 1) {
        f2_multiply(w, s[0], v[0], v[0]); f2_scale(w, s[0], s[0], 3);
        if (f2_recovery_inverse(context, v[1], s[0], 6)) return 1;
        f2_construction_cube(w, s[0], v[0]); f2_scale(w, s[0], s[0], 2);
        f2_construction_shift(w, s[0], s[0], 1);
        f2_multiply(w, state->mu, s[0], v[1]);
        f2_scale(w, s[0], state->source.v[0], 16);
        if (f2_recovery_inverse(context, v[2], s[0], 7)) return 1;
        f2_multiply(w, v[3], state->source.v[2], v[2]); /* xx */
        f2_multiply(w, v[4], state->source.v[1], v[2]); /* yy */
        f2_multiply(w, v[5], state->mu, state->mu); f2_scale(w, v[5], v[5], 9);
        f2_construction_cube(w, v[6], state->mu);
        f2_construction_shift(w, v[7], v[6], -1); /* mu³-1 */
        state->phase = 2;
    } else if (state->phase == 2) {
        f2_sum(w, s[0], v[3], v[4]); f2_sum(w, s[0], s[0], state->mu);
        if (f2_recovery_inverse(context, v[8], s[0], 8)) return 1;
        f2_scale(w, s[0], v[7], 12);
        f2_multiply(w, state->generator.v[0], s[0], v[8]);
        f2_difference(w, state->generator.v[0], state->generator.v[0], v[5]);
        f2_sum(w, s[0], state->generator.v[0], v[5]); f2_scale(w, s[0], s[0], 3);
        f2_difference(w, s[1], v[4], v[3]);
        f2_multiply(w, state->generator.v[1], s[0], s[1]);
        mpz_set_ui(state->generator.v[2], 1);
        f2_construction_shift(w, s[0], v[6], 8);
        f2_multiply(w, state->aa, state->mu, s[0]);
        f2_scale(w, state->aa, state->aa, 27); mpz_neg(state->aa, state->aa);
        f2_reduce(w, state->aa);
        f2_multiply(w, s[0], v[6], v[6]); f2_scale(w, s[1], v[6], 20);
        f2_difference(w, s[0], s[0], s[1]); f2_construction_shift(w, s[0], s[0], -8);
        f2_scale(w, state->bb, s[0], 54);
        state->phase = 3;
    } else if (state->phase == 3) {
        f2_multiply(w, s[0], state->generator.v[1], state->generator.v[1]);
        f2_construction_cube(w, s[1], state->generator.v[0]);
        f2_difference(w, s[0], s[0], s[1]);
        f2_multiply(w, s[1], state->aa, state->generator.v[0]);
        f2_difference(w, s[0], s[0], s[1]); f2_difference(w, s[0], s[0], state->bb);
        if (mpz_sgn(s[0])) { context->info.status = 6; return 1; }
        /* The original auxiliary scalar validation follows the checked map. */
        if (!state->scalar || state->scalar > F2_A_CAPACITY) {
            context->info.status = 8; return 1;
        }
        f2_auxiliary_infinity(&state->accumulator);
        state->bit = (long)bits64(state->scalar) - 1; state->addition = 0;
        state->phase = 4;
    } else if (state->phase == 4) {
        if (!state->addition) {
            if (f2_jacobian_double(context, &state->accumulator, &state->accumulator,
                                     state->aa, &state->reason)) return 1;
            if ((state->scalar >> state->bit) & 1u) { state->addition = 1; return 0; }
        } else {
            if (f2_jacobian_add(context, &state->accumulator, &state->accumulator,
                                  &state->generator, 1, 0, state->aa, &state->reason)) return 1;
            state->addition = 0;
        }
        if (--state->bit < 0) state->phase = 5;
    } else if (state->phase == 5) {
        if (!mpz_sgn(state->accumulator.v[2])) return f2_recovery_identity(context);
        if (f2_recovery_inverse(context, v[9], state->accumulator.v[2], 9)) return 1;
        f2_multiply(w, s[0], v[9], v[9]);
        f2_multiply(w, v[10], state->accumulator.v[0], s[0]); /* affine u */
        f2_multiply(w, s[0], s[0], v[9]);
        f2_multiply(w, v[11], state->accumulator.v[1], s[0]); /* affine v */
        state->phase = 6;
    } else if (state->phase == 6) {
        f2_sum(w, s[0], v[10], v[5]); f2_scale(w, s[0], s[0], 6);
        if (f2_recovery_inverse(context, v[12], s[0], 10)) return 1;
        mpz_set_ui(s[0], 2);
        if (f2_recovery_inverse(context, v[13], s[0], 11)) return 1;
        f2_multiply(w, v[13], v[13], state->mu);
        f2_scale(w, s[0], v[7], 36);
        f2_difference(w, s[1], s[0], v[11]);
        f2_sum(w, s[2], s[0], v[11]);
        f2_multiply(w, s[1], s[1], v[12]); f2_difference(w, s[1], s[1], v[13]);
        f2_multiply(w, s[2], s[2], v[12]); f2_difference(w, s[2], s[2], v[13]);
        mpz_set_ui(state->result.v[0], 1);
        f2_scale(w, state->result.v[1], s[2], 16);
        f2_scale(w, state->result.v[2], s[1], 16);
        state->phase = 7;
    } else {
        context->info.work += 16;
        for (unsigned i = 0; i < 3; ++i) {
            mpz_gcd(s[18], state->result.v[i], w->arithmetic->n);
            if (mpz_cmp_ui(s[18], 1) && mpz_cmp(s[18], w->arithmetic->n)) {
                mpz_set(context->factor, s[18]); state->reason = 12;
                context->info.status = 3; return 1;
            }
        }
        if (f2_unit(context, state->result.v[2])) { state->reason = 13; return 1; }
        w->model = 1; mpz_set_ui(w->a, 4096);
        mpz_mod(w->d, state->d, w->arithmetic->n);
        if (f2_membership(w, &state->result)) { context->info.status = 6; return 1; }
        context->info.status = 2; return 1;
    }
    return 0;
}

int b4_f2_recovery_get(const b4_f2_context *context, unsigned field, b4_atom *out) {
    if (!f2_recovery_active(context) || !out || field > 3) return -1;
    if (field == 3) {
        if (context->info.status != 3) return -1;
        export_value(out->data, &out->size, context->factor);
    } else {
        if (context->info.status != 2) return -1;
        export_value(out->data, &out->size, context->recovery->result.v[field]);
    }
    return 0;
}

unsigned b4_f2_recovery_reason(const b4_f2_context *context) {
    return context && context->recovery ? context->recovery->reason : 0;
}
