/* curve-package's existing Suyama-11/GKL construction and checked Edwards
 * maps. Auxiliary stream state survives later package/map rejection
 * independently. */
struct curve_family_construction_state {
    mpz_t n, value[16], package[5], denominators[4], inverses[4];
    curve_family_point edwards;
    uint64_t index, parameter;
    unsigned active, phase, bad_index, reason, family, fused, first;
    unsigned ready, point_ready;
    unsigned long long entries, maps;
};

unsigned ecm_curve_family_construction_abi(void) { return 1; }

static int curve_family_construction_active(const ecm_curve_family_context *context) {
    return context && context->construction && context->construction->active;
}

static void curve_family_construction_abort(ecm_curve_family_context *context) {
    if (context && context->construction) context->construction->active = 0;
}

static void curve_family_construction_free(ecm_curve_family_context *context) {
    curve_family_construction_state *state = context->construction;
    if (!state) return;
    mpz_clear(state->n);
    for (unsigned i = 0; i < 16; ++i) mpz_clear(state->value[i]);
    for (unsigned i = 0; i < 5; ++i) mpz_clear(state->package[i]);
    for (unsigned i = 0; i < 4; ++i) {
        mpz_clear(state->denominators[i]); mpz_clear(state->inverses[i]);
    }
    curve_family_point_clear(&state->edwards);
    free(state); context->construction = NULL;
}

static int curve_family_construction_allocate(ecm_curve_family_context *context) {
    if (context->construction) return 0;
    curve_family_construction_state *state = calloc(1, sizeof(*state));
    if (!state) return -2;
    mpz_init(state->n);
    for (unsigned i = 0; i < 16; ++i) mpz_init(state->value[i]);
    for (unsigned i = 0; i < 5; ++i) mpz_init(state->package[i]);
    for (unsigned i = 0; i < 4; ++i) {
        mpz_init(state->denominators[i]); mpz_init(state->inverses[i]);
    }
    curve_family_point_init(&state->edwards);
    context->construction = state;
    return 0;
}

static void curve_family_construction_shift(curve_family_arithmetic *w, mpz_ptr out,
                                   mpz_srcptr value, long constant) {
    if (constant >= 0) mpz_add_ui(out, value, (unsigned long)constant);
    else mpz_sub_ui(out, value, (unsigned long)-constant);
    curve_family_reduce(w, out);
}

static void curve_family_construction_cube(curve_family_arithmetic *w, mpz_ptr out, mpz_srcptr value) {
    curve_family_multiply(w, w->scratch[16], value, value);
    curve_family_multiply(w, out, w->scratch[16], value);
}

static int curve_family_construction_unit(ecm_curve_family_context *context, mpz_srcptr value,
                                  unsigned reason) {
    mpz_ptr divisor = context->math.scratch[18];
    ++context->info.work;
    mpz_gcd(divisor, value, context->math.arithmetic->n);
    if (!mpz_cmp_ui(divisor, 1)) return 0;
    context->construction->reason = reason;
    if (mpz_cmp(divisor, context->math.arithmetic->n)) {
        context->info.status = 3; mpz_set(context->factor, divisor);
    } else context->info.status = 4;
    return 1;
}

static int curve_family_construction_units(ecm_curve_family_context *context,
                                   mpz_srcptr *values, const unsigned *reasons,
                                   unsigned count) {
    unsigned saturated = 0;
    for (unsigned i = 0; i < count; ++i) {
        if (!curve_family_construction_unit(context, values[i], reasons[i])) continue;
        if (context->info.status == 3) return 1;
        saturated = reasons[i];
    }
    if (saturated) {
        context->info.status = 4; context->construction->reason = saturated;
        return 1;
    }
    context->info.status = 1;
    return 0;
}

static int curve_family_construction_inverse(ecm_curve_family_context *context, mpz_ptr out,
                                     mpz_srcptr value, unsigned known_unit) {
    curve_family_construction_state *state = context->construction;
    if (!state->first && !known_unit && curve_family_construction_unit(context, value, 6)) return 1;
    context->info.work += mpz_sizeinbase(state->n, 2) + (state->first && !known_unit);
    if (mpz_invert(out, value, state->n)) return 0;
    if (known_unit || !curve_family_construction_unit(context, value, 6)) {
        context->info.status = 6; state->reason = 0;
    }
    return 1;
}

static int curve_family_construction_batch(ecm_curve_family_context *context, unsigned count) {
    curve_family_construction_state *state = context->construction;
    curve_family_arithmetic *w = &context->math;
    mpz_srcptr values[4]; unsigned reasons[4];
    for (unsigned i = 0; i < count; ++i) { values[i] = state->denominators[i]; reasons[i] = 5; }
    if (curve_family_construction_units(context, values, reasons, count)) return 1;
    context->info.work += 3 * count;
    mpz_set_ui(context->product, 1);
    for (unsigned i = 0; i < count; ++i) {
        mpz_set(context->prefixes[i], context->product);
        curve_family_multiply(w, context->product, context->product, state->denominators[i]);
    }
    if (curve_family_construction_inverse(context, context->reciprocal, context->product, state->first)) return 1;
    for (unsigned i = count; i-- > 0;) {
        curve_family_multiply(w, state->inverses[i], context->reciprocal, context->prefixes[i]);
        curve_family_multiply(w, context->reciprocal, context->reciprocal, state->denominators[i]);
    }
    return 0;
}

static int curve_family_construction_verify_auxiliary(ecm_curve_family_context *context) {
    curve_family_arithmetic *w = &context->math;
    curve_family_auxiliary_state *aux = context->auxiliary;
    curve_family_point *point = &aux->working;
    mpz_t *s = w->scratch;
    if (curve_family_construction_unit(context, point->v[2], 8)) return 1;
    context->info.work += 32;
    curve_family_multiply(w, s[0], point->v[2], point->v[2]);
    curve_family_multiply(w, s[1], s[0], s[0]);
    curve_family_multiply(w, s[2], s[1], s[0]);
    curve_family_multiply(w, s[3], point->v[1], point->v[1]);
    curve_family_construction_cube(w, s[4], point->v[0]);
    curve_family_difference(w, s[3], s[3], s[4]);
    curve_family_multiply(w, s[4], aux->a, point->v[0]); curve_family_multiply(w, s[4], s[4], s[1]);
    curve_family_difference(w, s[3], s[3], s[4]);
    curve_family_multiply(w, s[4], aux->b, s[2]); curve_family_difference(w, s[3], s[3], s[4]);
    if (mpz_sgn(s[3])) { context->info.status = 6; return 1; }
    return 0;
}

static int curve_family_construction_suyama(ecm_curve_family_context *context) {
    curve_family_construction_state *state = context->construction;
    curve_family_arithmetic *w = &context->math;
    curve_family_point *point = &context->auxiliary->working;
    mpz_t *v = state->value, *p = state->package, *s = w->scratch;
    curve_family_multiply(w, v[0], point->v[2], point->v[2]);
    curve_family_scale(w, s[0], v[0], 3); curve_family_sum(w, s[0], point->v[0], s[0]);
    if (curve_family_construction_inverse(context, v[13], s[0], 0)) return 1;
    curve_family_scale(w, v[1], v[0], 216); curve_family_multiply(w, v[1], v[1], v[13]);
    curve_family_construction_shift(w, v[1], v[1], -1); /* sigma */
    curve_family_multiply(w, v[2], point->v[1], point->v[2]);
    curve_family_multiply(w, v[2], v[2], v[13]); curve_family_multiply(w, v[2], v[2], v[13]);
    curve_family_scale(w, v[2], v[2], 144); /* r */
    context->info.work += 32;
    curve_family_multiply(w, v[9], v[1], v[1]);
    curve_family_multiply(w, s[0], v[9], v[1]);
    curve_family_multiply(w, s[1], v[9], v[9]); curve_family_scale(w, s[1], s[1], 3);
    curve_family_scale(w, s[0], s[0], 8); curve_family_difference(w, s[1], s[1], s[0]);
    curve_family_scale(w, s[0], v[9], 46); curve_family_difference(w, s[1], s[1], s[0]);
    curve_family_scale(w, s[0], v[1], 40); curve_family_sum(w, s[1], s[1], s[0]);
    curve_family_construction_shift(w, s[1], s[1], 75);
    curve_family_multiply(w, s[0], v[2], v[2]); curve_family_difference(w, s[0], s[0], s[1]);
    if (mpz_sgn(s[0])) { context->info.status = 6; return 1; }
    curve_family_construction_shift(w, v[3], v[9], -5); curve_family_scale(w, v[4], v[1], 4);
    curve_family_construction_shift(w, v[11], v[1], -1);
    curve_family_construction_shift(w, v[12], v[1], 5);
    curve_family_construction_shift(w, v[14], v[9], 5);
    mpz_srcptr values[] = {v[3], v[4], v[2], v[11], v[12], v[14]};
    unsigned reasons[] = {9, 9, 9, 9, 9, 9};
    if (curve_family_construction_units(context, values, reasons, 6)) return 1;
    context->info.work += 56;
    curve_family_construction_cube(w, v[5], v[3]); curve_family_construction_cube(w, v[6], v[4]);
    curve_family_difference(w, s[0], v[4], v[3]); curve_family_construction_cube(w, v[7], s[0]);
    curve_family_scale(w, s[0], v[3], 3); curve_family_sum(w, s[0], s[0], v[4]);
    curve_family_multiply(w, v[7], v[7], s[0]); /* alpha */
    curve_family_multiply(w, v[8], v[5], v[4]); curve_family_scale(w, v[8], v[8], 16); /* beta */
    mpz_set(state->denominators[0], v[8]); mpz_set(state->denominators[1], v[6]);
    curve_family_multiply(w, state->denominators[2], v[2], v[1]);
    curve_family_scale(w, state->denominators[2], state->denominators[2], 2);
    if (state->fused) mpz_set(state->denominators[3], v[7]);
    if (curve_family_construction_batch(context, state->fused ? 4 : 3)) return 1;
    curve_family_multiply(w, p[0], v[7], state->inverses[0]);
    curve_family_multiply(w, p[2], v[5], state->inverses[1]);
    curve_family_multiply(w, p[3], p[2], v[11]); curve_family_multiply(w, p[3], p[3], v[12]);
    curve_family_multiply(w, p[3], p[3], v[14]); curve_family_multiply(w, p[3], p[3], state->inverses[2]);
    mpz_set(p[4], v[1]);
    return 0;
}

static int curve_family_construction_gkl(ecm_curve_family_context *context) {
    curve_family_construction_state *state = context->construction;
    curve_family_arithmetic *w = &context->math;
    curve_family_point *point = &context->auxiliary->working;
    mpz_t *v = state->value, *p = state->package, *s = w->scratch;
    if (curve_family_construction_inverse(context, v[13], point->v[2], 0)) return 1;
    context->info.work += 64;
    curve_family_multiply(w, s[0], v[13], v[13]);
    curve_family_multiply(w, v[3], point->v[0], s[0]);
    curve_family_multiply(w, s[0], s[0], v[13]); curve_family_multiply(w, v[4], point->v[1], s[0]);
    curve_family_construction_shift(w, s[0], v[4], -108);
    if (curve_family_construction_inverse(context, v[14], s[0], 0)) return 1;
    curve_family_construction_shift(w, v[1], v[3], 12); curve_family_scale(w, v[1], v[1], 12);
    curve_family_multiply(w, v[1], v[1], v[14]); /* t */
    curve_family_multiply(w, v[5], v[1], v[1]); curve_family_multiply(w, v[6], v[5], v[1]);
    curve_family_multiply(w, v[7], v[5], v[5]); curve_family_multiply(w, v[8], v[5], v[6]);
    curve_family_multiply(w, v[9], v[6], v[6]);
    curve_family_construction_shift(w, state->denominators[0], v[5], -4);
    curve_family_scale(w, s[0], v[6], 6); curve_family_sum(w, s[0], s[0], v[7]);
    curve_family_scale(w, s[1], v[5], 12); curve_family_sum(w, s[0], s[0], s[1]);
    curve_family_scale(w, s[1], v[1], 16); curve_family_sum(w, state->denominators[1], s[0], s[1]);
    curve_family_scale(w, s[0], v[8], 6); curve_family_sum(w, s[0], s[0], v[9]);
    curve_family_scale(w, s[1], v[7], 10); curve_family_sum(w, s[0], s[0], s[1]);
    curve_family_scale(w, s[1], v[6], 16); curve_family_sum(w, s[0], s[0], s[1]);
    curve_family_scale(w, s[1], v[5], 48); curve_family_sum(w, s[0], s[0], s[1]);
    curve_family_scale(w, s[1], v[1], 64); curve_family_sum(w, state->denominators[2], s[0], s[1]);
    if (curve_family_construction_batch(context, 3)) return 1;
    curve_family_scale(w, s[0], v[1], 4); curve_family_sum(w, s[0], s[0], v[5]);
    curve_family_multiply(w, s[0], s[0], state->inverses[0]);
    curve_family_multiply(w, v[10], s[0], s[0]); curve_family_multiply(w, v[10], v[10], v[10]);
    mpz_neg(v[10], v[10]); curve_family_reduce(w, v[10]); /* d=-e^4 */
    curve_family_scale(w, s[0], v[6], 2); curve_family_scale(w, s[1], v[5], 2); curve_family_sum(w, s[0], s[0], s[1]);
    curve_family_scale(w, s[1], v[1], 8); curve_family_difference(w, s[0], s[0], s[1]);
    curve_family_construction_shift(w, s[0], s[0], -8);
    curve_family_multiply(w, v[11], s[0], state->inverses[1]); /* xe */
    curve_family_scale(w, s[0], v[8], 6); curve_family_sum(w, s[0], s[0], v[9]);
    curve_family_scale(w, s[1], v[7], 10); curve_family_sum(w, s[0], s[0], s[1]);
    curve_family_scale(w, s[1], v[6], 16); curve_family_difference(w, s[0], s[0], s[1]);
    curve_family_scale(w, s[1], v[5], 48); curve_family_difference(w, s[0], s[0], s[1]);
    curve_family_scale(w, s[1], v[1], 32); curve_family_difference(w, s[0], s[0], s[1]);
    curve_family_construction_shift(w, s[0], s[0], -32);
    curve_family_multiply(w, v[12], s[0], state->inverses[2]); /* ye */
    if (curve_family_construction_unit(context, v[10], 12)) return 1;
    curve_family_multiply(w, s[0], v[11], v[11]); curve_family_multiply(w, s[1], v[12], v[12]);
    curve_family_difference(w, s[2], s[1], s[0]); curve_family_construction_shift(w, s[2], s[2], -1);
    curve_family_multiply(w, s[0], s[0], s[1]); curve_family_multiply(w, s[0], s[0], v[10]);
    curve_family_difference(w, s[2], s[2], s[0]);
    if (mpz_sgn(s[2])) { context->info.status = 6; return 1; }
    curve_family_construction_shift(w, state->denominators[0], v[10], 1);
    mpz_set_ui(s[0], 1); curve_family_difference(w, state->denominators[1], s[0], v[12]);
    mpz_set(state->denominators[2], v[11]);
    if (curve_family_construction_batch(context, 3)) return 1;
    mpz_set(p[0], state->inverses[0]);
    curve_family_construction_shift(w, p[2], v[12], 1);
    curve_family_multiply(w, p[2], p[2], state->inverses[1]);
    curve_family_multiply(w, p[3], p[2], state->inverses[2]);
    mpz_set(p[4], v[1]);
    return 0;
}

static int curve_family_construction_package(ecm_curve_family_context *context) {
    curve_family_construction_state *state = context->construction;
    curve_family_arithmetic *w = &context->math;
    mpz_t *p = state->package, *s = w->scratch;
    curve_family_scale(w, s[0], p[0], 4); curve_family_construction_shift(w, state->value[15], s[0], -2);
    mpz_neg(p[1], s[0]); curve_family_reduce(w, p[1]);
    curve_family_construction_shift(w, s[1], state->value[15], -2);
    curve_family_construction_shift(w, s[2], state->value[15], 2);
    mpz_srcptr values[] = {s[1], s[2]}; unsigned reasons[] = {10, 11};
    if (curve_family_construction_units(context, values, reasons, 2)) return 1;
    context->info.work += 24;
    curve_family_multiply(w, s[0], p[3], p[3]); curve_family_multiply(w, s[0], s[0], p[1]);
    curve_family_construction_cube(w, s[1], p[2]); curve_family_difference(w, s[0], s[0], s[1]);
    curve_family_multiply(w, s[1], p[2], p[2]); curve_family_multiply(w, s[1], s[1], state->value[15]);
    curve_family_difference(w, s[0], s[0], s[1]); curve_family_difference(w, s[0], s[0], p[2]);
    if (mpz_sgn(s[0])) { context->info.status = 6; return 1; }
    return 0;
}

int ecm_curve_family_setup_begin(ecm_curve_family_context *context, unsigned long long index,
                       unsigned long long parameter, unsigned fused) {
    if (curve_family_auxiliary_inputs(context, index, parameter) ||
        context->info.status == 1 || fused > 1) return -1;
    if (curve_family_construction_allocate(context)) return -2;
    ecm_curve_family_abort(context);
    curve_family_construction_state *state = context->construction;
    mpz_set(state->n, context->auxiliary->n);
    mpz_set(context->math.arithmetic->n, state->n);
    state->index = index; state->parameter = parameter;
    state->family = context->auxiliary->family; state->fused = fused;
    state->first = !!(context->auxiliary->flags & CURVE_FAMILY_A_INVERSE_FIRST);
    state->active = 1; state->phase = state->bad_index = state->reason = 0;
    state->ready = state->point_ready = 0; ++state->entries;
    memset(&context->info, 0, sizeof(context->info));
    context->info.status = 1; context->info.model = state->family;
    context->info.instructions = 272;
    atomic_store(&context->cancel, 0); mpz_set_ui(context->factor, 0);
    return 0;
}

int ecm_curve_family_setup_map(ecm_curve_family_context *context) {
    if (!context || !context->construction || !context->construction->ready ||
        context->info.status == 1 || ecm_ready(context->math.arithmetic)) return -1;
    ecm_curve_family_abort(context);
    curve_family_construction_state *state = context->construction;
    state->active = 1; state->phase = 7; state->reason = state->point_ready = 0;
    ++state->maps;
    mpz_set(context->math.arithmetic->n, state->n);
    memset(&context->info, 0, sizeof(context->info));
    context->info.status = 1; context->info.instructions = 2;
    atomic_store(&context->cancel, 0); mpz_set_ui(context->factor, 0);
    return 0;
}

static int curve_family_construction_action(ecm_curve_family_context *context) {
    curve_family_construction_state *state = context->construction;
    curve_family_arithmetic *w = &context->math;
    mpz_t *s = w->scratch, *v = state->value, *p = state->package;
    if (context->construction_cancel_phase &&
        context->construction_cancel_phase == state->phase) {
        context->info.status = 5; return 1;
    }
    if (state->phase == 2) {
        if (!curve_family_auxiliary_action(context)) return 0;
        if (context->info.status != 2) {
            state->reason = context->auxiliary->reason;
            return 1;
        }
        context->auxiliary->active = 0;
        context->info.status = 1; state->phase = 3;
        return 0;
    }
    ++context->info.position;
    if (state->phase == 0) {
        static const unsigned primes[] = {2, 3, 5, 7};
        mpz_set_ui(s[0], primes[state->bad_index]);
        if (curve_family_construction_unit(context, s[0], 7)) return 1;
        if (++state->bad_index == (state->family ? 2u : 4u)) state->phase = 1;
    } else if (state->phase == 1) {
        curve_family_auxiliary_start(context, state->index, state->parameter);
        state->phase = 2;
    } else if (state->phase == 3) {
        if (curve_family_construction_verify_auxiliary(context)) return 1;
        state->phase = 4;
    } else if (state->phase == 4) {
        if (state->family ? curve_family_construction_gkl(context) : curve_family_construction_suyama(context)) return 1;
        state->phase = 5;
    } else if (state->phase == 5) {
        if (curve_family_construction_package(context)) return 1;
        state->phase = 6;
    } else if (state->phase == 6) {
        if (!state->family && state->fused) {
            curve_family_multiply(w, v[10], v[8], state->inverses[3]);
            curve_family_construction_shift(w, v[10], v[10], -1);
        }
        state->ready = 1; context->info.status = 2;
        return 1;
    } else if (state->phase == 7) {
        context->info.work += 18;
        curve_family_construction_shift(w, s[0], p[2], 1);
        curve_family_multiply(w, state->edwards.v[2], p[3], s[0]);
        if (curve_family_construction_unit(context, state->edwards.v[2], 13)) return 1;
        if (!state->fused) {
            if (curve_family_construction_inverse(context, v[10], p[0], 0)) return 1;
            curve_family_construction_shift(w, v[10], v[10], -1);
        }
        curve_family_construction_shift(w, s[1], v[10], 1);
        curve_family_multiply(w, s[1], s[1], p[0]);
        if (mpz_cmp_ui(s[1], 1)) { context->info.status = 6; return 1; }
        curve_family_multiply(w, state->edwards.v[0], p[2], s[0]);
        curve_family_construction_shift(w, s[1], p[2], -1);
        curve_family_multiply(w, state->edwards.v[1], p[3], s[1]);
        curve_family_multiply(w, state->edwards.v[3], p[2], s[1]);
        state->edwards.extended = 1;
        state->phase = 8;
    } else if (state->phase == 8) {
        mpz_set_si(w->a, -1); mpz_set(w->d, v[10]); w->model = 0;
        if (curve_family_membership(w, &state->edwards)) { context->info.status = 6; return 1; }
        state->point_ready = 1; context->info.status = 2;
        context->info.output_extended = 1;
        return 1;
    } else { context->info.status = 6; return 1; }
    return 0;
}

int ecm_curve_family_setup_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out) {
    if (!curve_family_construction_active(context) || !out || field > 11) return -1;
    const curve_family_construction_state *state = context->construction;
    if (field == 11) {
        if (context->info.status != 3) return -1;
        export_value(out->data, &out->size, context->factor);
        return 0;
    }
    if (context->info.status != 2 || !state->ready) return -1;
    if (field < 5) export_value(out->data, &out->size, state->package[field]);
    else if (field == 5) {
        if (!state->fused) return -1;
        export_value(out->data, &out->size, state->value[10]);
    } else {
        if (!state->point_ready) return -1;
        export_value(out->data, &out->size, field == 10 ? state->value[10] : state->edwards.v[field - 6]);
    }
    return 0;
}

unsigned long long ecm_curve_family_setup_stat(const ecm_curve_family_context *context, unsigned field) {
    if (!context || !context->construction) return 0;
    const curve_family_construction_state *state = context->construction;
    switch (field) {
        case 0: return state->reason;
        case 1: return state->phase;
        case 2: return state->ready;
        case 3: return state->point_ready;
        case 4: return state->family;
        case 5: return state->parameter;
        case 6: return state->entries;
        case 7: return state->maps;
        default: return 0;
    }
}

int ecm_curve_family_setup_faults(ecm_curve_family_context *context, unsigned cancel_phase) {
    if (!context || cancel_phase > 8) return -1;
    context->construction_cancel_phase = cancel_phase;
    return 0;
}
