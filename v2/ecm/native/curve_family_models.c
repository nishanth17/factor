/* Finite general-a JKL setup and checked full Montgomery/cubic images. */
struct curve_family_models_state {
    curve_family_point point;
    mpz_t a, d, tn, td, value[16], package[4], denominators[3], inverses[3];
    unsigned active, mode, phase, hessian, reason, scale;
};

unsigned ecm_curve_family_models_abi(void) { return 1; }

static int curve_family_models_active(const ecm_curve_family_context *context) {
    return context && context->models && context->models->active;
}

static void curve_family_models_abort(ecm_curve_family_context *context) {
    if (context && context->models) context->models->active = 0;
}

static void curve_family_models_free(ecm_curve_family_context *context) {
    curve_family_models_state *state = context->models;
    if (!state) return;
    curve_family_point_clear(&state->point);
    mpz_clears(state->a, state->d, state->tn, state->td, NULL);
    for (unsigned i = 0; i < 16; ++i) mpz_clear(state->value[i]);
    for (unsigned i = 0; i < 4; ++i) mpz_clear(state->package[i]);
    for (unsigned i = 0; i < 3; ++i) {
        mpz_clear(state->denominators[i]); mpz_clear(state->inverses[i]);
    }
    free(state); context->models = NULL;
}

static int curve_family_models_prepare(ecm_curve_family_context *context, ecm_value n, unsigned mode) {
    if (!context || context->info.status == 1 || !canonical(n, 128) ||
        ecm_ready(context->math.arithmetic)) return -1;
    if (!context->models) {
        curve_family_models_state *state = calloc(1, sizeof(*state));
        if (!state) return -2;
        curve_family_point_init(&state->point);
        mpz_inits(state->a, state->d, state->tn, state->td, NULL);
        for (unsigned i = 0; i < 16; ++i) mpz_init(state->value[i]);
        for (unsigned i = 0; i < 4; ++i) mpz_init(state->package[i]);
        for (unsigned i = 0; i < 3; ++i) {
            mpz_init(state->denominators[i]); mpz_init(state->inverses[i]);
        }
        context->models = state;
    }
    ecm_curve_family_abort(context);
    import_value(context->math.arithmetic->n, n);
    context->math.arithmetic->modulus_size = context->math.arithmetic->a24_size = 0;
    if (mpz_cmp_ui(context->math.arithmetic->n, 3) < 0 ||
        !mpz_odd_p(context->math.arithmetic->n)) return -1;
    context->models->active = 1; context->models->mode = mode;
    context->models->phase = context->models->reason = 0;
    memset(&context->info, 0, sizeof(context->info));
    context->info.status = 1; context->info.model = 6 + mode;
    mpz_set_ui(context->factor, 0); atomic_store(&context->cancel, 0);
    return 0;
}

static int curve_family_models_unit(ecm_curve_family_context *context, mpz_srcptr value, unsigned reason) {
    if (!curve_family_unit(context, value)) return 0;
    context->models->reason = reason;
    return 1;
}

static int curve_family_models_units(ecm_curve_family_context *context, mpz_srcptr *values,
                             const unsigned *reasons, unsigned count) {
    unsigned saturated = 0;
    for (unsigned i = 0; i < count; ++i) {
        if (!curve_family_models_unit(context, values[i], reasons[i])) continue;
        if (context->info.status == 3) return 1;
        saturated = reasons[i];
    }
    if (saturated) {
        context->info.status = 4; context->models->reason = saturated;
        return 1;
    }
    context->info.status = 1;
    return 0;
}

static int curve_family_models_batch(ecm_curve_family_context *context, unsigned count) {
    curve_family_models_state *state = context->models;
    curve_family_arithmetic *w = &context->math;
    mpz_srcptr values[3]; unsigned reasons[3];
    for (unsigned i = 0; i < count; ++i) { values[i] = state->denominators[i]; reasons[i] = 5; }
    if (curve_family_models_units(context, values, reasons, count)) return 1;
    context->info.work += 3 * count + mpz_sizeinbase(w->arithmetic->n, 2);
    mpz_set_ui(context->product, 1);
    for (unsigned i = 0; i < count; ++i) {
        mpz_set(context->prefixes[i], context->product);
        curve_family_multiply(w, context->product, context->product, state->denominators[i]);
    }
    if (!mpz_invert(context->reciprocal, context->product, w->arithmetic->n)) {
        context->info.status = 6; return 1;
    }
    for (unsigned i = count; i-- > 0;) {
        curve_family_multiply(w, state->inverses[i], context->reciprocal, context->prefixes[i]);
        curve_family_multiply(w, context->reciprocal, context->reciprocal, state->denominators[i]);
    }
    return 0;
}

int ecm_curve_family_models_setup_begin(ecm_curve_family_context *context, ecm_value n,
                               const ecm_value *row, unsigned negatives,
                               unsigned hessian) {
    if (!row || negatives & ~31u || hessian > 1) return -1;
    /* Signed rational chart coordinates use the same bounded transport
     * as the native point API. Published catalogue values can exceed a word. */
    for (unsigned i = 0; i < 5; ++i) if (!canonical(row[i], 128)) return -1;
    int status = curve_family_models_prepare(context, n, 0);
    if (status) return status;
    curve_family_models_state *state = context->models;
    for (unsigned i = 0; i < 5; ++i) {
        import_value(state->value[i], row[i]);
        if (negatives & (1u << i)) mpz_neg(state->value[i], state->value[i]);
    }
    state->hessian = hessian;
    return 0;
}

static int curve_family_models_setup(ecm_curve_family_context *context) {
    curve_family_models_state *state = context->models;
    curve_family_arithmetic *w = &context->math;
    mpz_t *v = state->value, *s = w->scratch;
    if (state->phase == 0) {
        context->info.work += 64;
        if (!state->hessian) {
            curve_family_multiply(w, s[0], v[0], v[1]);
            curve_family_difference(w, s[1], v[0], v[1]);
            curve_family_multiply(w, s[1], s[1], s[0]);
        } else {
            curve_family_construction_cube(w, s[0], v[1]);
            curve_family_scale(w, s[1], v[0], 27); curve_family_difference(w, s[1], s[1], s[0]);
            curve_family_multiply(w, s[1], s[1], v[0]);
        }
        mpz_set_ui(s[2], 6);
        mpz_srcptr values[] = {s[2], s[1]}; unsigned reasons[] = {1, 2};
        if (curve_family_models_units(context, values, reasons, 2)) return 1;
        state->phase = 1;
    } else if (state->phase == 1) {
        mpz_mod(state->a, v[0], w->arithmetic->n);
        mpz_mod(state->d, v[1], w->arithmetic->n);
        mpz_set(w->a, state->a); mpz_set(w->d, state->d); w->model = state->hessian;
        if (!state->hessian) {
            curve_family_multiply(w, state->point.v[0], v[2], v[4]);
            curve_family_multiply(w, state->point.v[1], v[3], v[4]);
            curve_family_multiply(w, state->point.v[2], v[4], v[4]);
            curve_family_multiply(w, state->point.v[3], v[2], v[3]);
        } else {
            for (unsigned i = 0; i < 3; ++i)
                mpz_mod(state->point.v[i], v[i + 2], w->arithmetic->n);
            mpz_set_ui(state->point.v[3], 0);
        }
        state->point.extended = !state->hessian; state->phase = 2;
    } else {
        context->info.work += 16;
        for (unsigned i = 0; i < (state->hessian ? 3u : 4u); ++i) {
            mpz_gcd(s[18], state->point.v[i], w->arithmetic->n);
            if (mpz_cmp_ui(s[18], 1) && mpz_cmp(s[18], w->arithmetic->n)) {
                mpz_set(context->factor, s[18]); context->info.status = 3;
                state->reason = 3; return 1;
            }
        }
        if (curve_family_models_unit(context, state->point.v[2], 4)) return 1;
        if (curve_family_membership(w, &state->point)) { context->info.status = 6; return 1; }
        context->info.status = 2; context->info.output_extended = !state->hessian;
        return 1;
    }
    return 0;
}

static int curve_family_models_import_point(ecm_curve_family_context *context, const ecm_value *point) {
    if (!point) return -1;
    for (unsigned i = 0; i < 3; ++i) {
        if (!canonical(point[i], 128)) return -1;
        import_value(context->models->point.v[i], point[i]);
        if (mpz_cmp(context->models->point.v[i], context->math.arithmetic->n) >= 0)
            return -1;
    }
    return 0;
}

int ecm_curve_family_models_montgomery_begin(ecm_curve_family_context *context, ecm_value n,
                                    ecm_value a, ecm_value d,
                                    const ecm_value *point) {
    if (!canonical(a, 128) || !canonical(d, 128)) return -1;
    int status = curve_family_models_prepare(context, n, 1);
    if (status) return status;
    import_value(context->models->a, a); import_value(context->models->d, d);
    if (mpz_cmp(context->models->a, context->math.arithmetic->n) >= 0 ||
        mpz_cmp(context->models->d, context->math.arithmetic->n) >= 0) return -1;
    return curve_family_models_import_point(context, point);
}

static int curve_family_models_montgomery(ecm_curve_family_context *context) {
    curve_family_models_state *state = context->models;
    curve_family_arithmetic *w = &context->math;
    mpz_t *p = state->package, *s = w->scratch, *v = state->value;
    curve_family_point *point = &state->point;
    if (state->phase == 0) {
        context->info.work += 32;
        curve_family_difference(w, state->denominators[0], state->a, state->d);
        curve_family_difference(w, state->denominators[1], point->v[2], point->v[1]);
        mpz_set(state->denominators[2], point->v[0]); state->phase = 1;
    } else if (state->phase == 1) {
        if (curve_family_models_batch(context, 3)) return 1;
        state->phase = 2;
    } else {
        curve_family_sum(w, v[0], state->a, state->d); curve_family_scale(w, v[0], v[0], 2);
        curve_family_multiply(w, v[0], v[0], state->inverses[0]);
        curve_family_scale(w, p[1], state->inverses[0], 4);
        curve_family_sum(w, p[2], point->v[2], point->v[1]);
        curve_family_multiply(w, p[2], p[2], state->inverses[1]);
        curve_family_multiply(w, p[3], p[2], point->v[2]);
        curve_family_multiply(w, p[3], p[3], state->inverses[2]);
        curve_family_multiply(w, s[0], p[3], p[3]); curve_family_multiply(w, s[0], s[0], p[1]);
        curve_family_construction_cube(w, s[1], p[2]); curve_family_difference(w, s[0], s[0], s[1]);
        curve_family_multiply(w, s[1], p[2], p[2]); curve_family_multiply(w, s[1], s[1], v[0]);
        curve_family_difference(w, s[0], s[0], s[1]); curve_family_difference(w, s[0], s[0], p[2]);
        if (mpz_sgn(s[0])) { context->info.status = 6; return 1; }
        curve_family_multiply(w, p[0], state->a, state->inverses[0]);
        curve_family_multiply(w, s[0], v[0], v[0]); curve_family_construction_shift(w, s[0], s[0], -4);
        if (curve_family_models_unit(context, s[0], 6)) return 1;
        context->info.status = 2; return 1;
    }
    return 0;
}

int ecm_curve_family_models_cubic_begin(ecm_curve_family_context *context, ecm_value n,
                               ecm_value tn, ecm_value td, ecm_value a,
                               const ecm_value *point) {
    if (!canonical(tn, 8) || !canonical(td, 8) || !canonical(a, 8)) return -1;
    int status = curve_family_models_prepare(context, n, 2);
    if (status) return status;
    import_value(context->models->tn, tn); import_value(context->models->td, td);
    import_value(context->models->a, a);
    return curve_family_models_import_point(context, point);
}

static int curve_family_models_cubic(ecm_curve_family_context *context) {
    curve_family_models_state *state = context->models;
    curve_family_arithmetic *w = &context->math;
    mpz_t *v = state->value, *p = state->package, *s = w->scratch;
    if (state->phase == 0) {
        state->scale = 0;
        for (unsigned h = 1; h <= 1024; ++h) {
            if (!mpz_cmp_ui(state->a, (unsigned long)h * h * h)) { state->scale = h; break; }
        }
        if (!state->scale) { context->info.status = 7; return 1; }
        context->info.work += 128;
        mpz_mod(state->denominators[0], state->td, w->arithmetic->n);
        curve_family_multiply(w, state->denominators[1], state->tn, state->tn);
        curve_family_scale(w, state->denominators[1], state->denominators[1], 3);
        curve_family_scale(w, state->denominators[2], state->point.v[0], state->scale);
        state->phase = 1;
    } else if (state->phase == 1) {
        if (curve_family_models_batch(context, 3)) return 1;
        curve_family_multiply(w, v[0], state->tn, state->inverses[0]); /* t */
        curve_family_construction_cube(w, s[0], state->tn); curve_family_scale(w, s[0], s[0], 2);
        curve_family_construction_cube(w, s[1], state->td); curve_family_sum(w, s[0], s[0], s[1]);
        curve_family_multiply(w, v[1], s[0], state->inverses[1]);
        curve_family_multiply(w, v[1], v[1], state->inverses[0]); /* mu */
        curve_family_multiply(w, v[2], state->point.v[2], state->inverses[2]);
        curve_family_multiply(w, v[3], state->point.v[1], state->inverses[2]);
        curve_family_sum(w, state->denominators[0], v[2], v[3]);
        curve_family_sum(w, state->denominators[0], state->denominators[0], v[1]);
        curve_family_scale(w, s[0], v[0], 2); curve_family_sum(w, state->denominators[1], s[0], v[1]);
        state->phase = 2;
    } else if (state->phase == 2) {
        if (curve_family_models_batch(context, 2)) return 1;
        curve_family_construction_cube(w, v[11], v[1]);
        curve_family_construction_shift(w, v[4], v[11], -1);
        curve_family_multiply(w, v[5], v[1], v[1]); curve_family_scale(w, v[5], v[5], 9);
        curve_family_scale(w, s[0], v[4], 12);
        curve_family_multiply(w, v[6], s[0], state->inverses[0]); curve_family_difference(w, v[6], v[6], v[5]);
        curve_family_multiply(w, v[10], s[0], state->inverses[1]); curve_family_difference(w, v[10], v[10], v[5]);
        curve_family_sum(w, s[0], v[6], v[5]); curve_family_scale(w, s[0], s[0], 3);
        curve_family_difference(w, s[1], v[3], v[2]); curve_family_multiply(w, v[7], s[0], s[1]);
        curve_family_construction_shift(w, s[0], v[11], 8);
        curve_family_multiply(w, v[8], v[1], s[0]); curve_family_scale(w, v[8], v[8], 27);
        /* curve_family_scale takes an unsigned small constant; apply this sign exactly. */
        mpz_neg(v[8], v[8]); curve_family_reduce(w, v[8]);
        curve_family_multiply(w, v[12], v[11], v[11]); curve_family_scale(w, s[0], v[11], 20);
        curve_family_difference(w, s[0], v[12], s[0]); curve_family_construction_shift(w, s[0], s[0], -8);
        curve_family_scale(w, v[9], s[0], 54); state->phase = 3;
    } else {
        curve_family_multiply(w, s[0], v[7], v[7]);
        curve_family_construction_cube(w, s[1], v[6]); curve_family_difference(w, s[0], s[0], s[1]);
        curve_family_multiply(w, s[1], v[8], v[6]); curve_family_difference(w, s[0], s[0], s[1]);
        curve_family_difference(w, s[0], s[0], v[9]);
        curve_family_construction_cube(w, s[1], v[10]);
        curve_family_multiply(w, s[2], v[8], v[10]); curve_family_sum(w, s[1], s[1], s[2]);
        curve_family_sum(w, s[1], s[1], v[9]);
        if (mpz_sgn(s[0]) || mpz_sgn(s[1])) { context->info.status = 6; return 1; }
        curve_family_scale(w, p[0], v[10], 3);
        curve_family_multiply(w, p[1], v[10], v[10]); curve_family_scale(w, p[1], p[1], 3);
        curve_family_sum(w, p[1], p[1], v[8]); curve_family_difference(w, p[2], v[6], v[10]);
        mpz_set(p[3], v[7]);
        curve_family_multiply(w, s[0], p[2], p[2]); curve_family_multiply(w, s[1], p[0], p[2]);
        curve_family_sum(w, s[0], s[0], s[1]); curve_family_sum(w, s[0], s[0], p[1]);
        curve_family_multiply(w, s[0], s[0], p[2]); curve_family_multiply(w, s[1], p[3], p[3]);
        curve_family_difference(w, s[0], s[1], s[0]);
        if (mpz_sgn(s[0])) { context->info.status = 6; return 1; }
        curve_family_multiply(w, s[0], p[0], p[0]); curve_family_scale(w, s[1], p[1], 4);
        curve_family_difference(w, s[0], s[0], s[1]);
        mpz_srcptr values[] = {p[1], s[0], p[2]}; unsigned reasons[] = {7, 8, 9};
        if (curve_family_models_units(context, values, reasons, 3)) return 1;
        context->info.status = 2; return 1;
    }
    return 0;
}

static int curve_family_models_action(ecm_curve_family_context *context) {
    ++context->info.position;
    if (context->models->mode == 1) return curve_family_models_montgomery(context);
    if (context->models->mode == 2) return curve_family_models_cubic(context);
    return curve_family_models_setup(context);
}

int ecm_curve_family_models_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out) {
    if (!curve_family_models_active(context) || !out || field > 10) return -1;
    const curve_family_models_state *state = context->models;
    if (field == 10) {
        if (context->info.status != 3) return -1;
        export_value(out->data, &out->size, context->factor); return 0;
    }
    if (context->info.status != 2) return -1;
    if (field < 4) {
        if (state->mode || (field == 3 && state->hessian)) return -1;
        export_value(out->data, &out->size, state->point.v[field]);
    } else if (field < 6) {
        if (state->mode) return -1;
        export_value(out->data, &out->size, field == 4 ? state->a : state->d);
    } else {
        if (!state->mode) return -1;
        export_value(out->data, &out->size, state->package[field - 6]);
    }
    return 0;
}

unsigned ecm_curve_family_models_reason(const ecm_curve_family_context *context) {
    return context && context->models ? context->models->reason : 0;
}
