/* Current quotient/Cd construction, full maps and binary Kummer controls. */
#define F2_K_CD 1u
#define F2_K_SQUARES 2u
#define F2_K_NORMALIZE 4u
#define F2_K_FIRST 8u
#define F2_K_NATIVE_DOUBLE 16u
#define F2_K_ROOT 32u

struct f2_kummer_state {
    b4_f2_schedule *program;
    f2_point base, left, right, doubled, added, input;
    mpz_t coefficient, root, inverse_root;
    mpz_t value[16], package[7], denominators[4], inverses[4];
    size_t pc;
    uint64_t parameter;
    unsigned active, mode, phase, flags, reason;
};

unsigned b4_f2_kummer_abi(void) { return 1; }

static int f2_kummer_active(const b4_f2_context *context) {
    return context && context->kummer && context->kummer->active;
}

static void f2_kummer_abort(b4_f2_context *context) {
    if (!context || !context->kummer) return;
    f2_kummer_state *state = context->kummer;
    if (state->program) atomic_fetch_sub(&state->program->borrowers, 1);
    state->program = NULL; state->active = 0;
}

static void f2_kummer_free(b4_f2_context *context) {
    if (!context->kummer) return;
    f2_kummer_abort(context);
    f2_kummer_state *state = context->kummer;
    f2_point_clear(&state->base); f2_point_clear(&state->left);
    f2_point_clear(&state->right); f2_point_clear(&state->doubled);
    f2_point_clear(&state->added); f2_point_clear(&state->input);
    mpz_clears(state->coefficient, state->root, state->inverse_root, NULL);
    for (unsigned i = 0; i < 16; ++i) mpz_clear(state->value[i]);
    for (unsigned i = 0; i < 7; ++i) mpz_clear(state->package[i]);
    for (unsigned i = 0; i < 4; ++i) {
        mpz_clear(state->denominators[i]); mpz_clear(state->inverses[i]);
    }
    free(state); context->kummer = NULL;
}

static int f2_kummer_allocate(b4_f2_context *context) {
    if (context->kummer) return 0;
    f2_kummer_state *state = calloc(1, sizeof(*state));
    if (!state) return -2;
    f2_point_init(&state->base); f2_point_init(&state->left);
    f2_point_init(&state->right); f2_point_init(&state->doubled);
    f2_point_init(&state->added); f2_point_init(&state->input);
    mpz_inits(state->coefficient, state->root, state->inverse_root, NULL);
    for (unsigned i = 0; i < 16; ++i) mpz_init(state->value[i]);
    for (unsigned i = 0; i < 7; ++i) mpz_init(state->package[i]);
    for (unsigned i = 0; i < 4; ++i) {
        mpz_init(state->denominators[i]); mpz_init(state->inverses[i]);
    }
    context->kummer = state;
    return 0;
}

static int f2_kummer_prepare(b4_f2_context *context, b4_value n) {
    if (!context || context->info.status == 1 || !canonical(n, 128) ||
        b4_ready(context->math.arithmetic)) return -1;
    if (f2_kummer_allocate(context)) return -2;
    b4_f2_abort(context);
    import_value(context->math.arithmetic->n, n);
    context->math.arithmetic->modulus_size = context->math.arithmetic->a24_size = 0;
    if (mpz_cmp_ui(context->math.arithmetic->n, 3) < 0 ||
        !mpz_odd_p(context->math.arithmetic->n)) return -1;
    f2_kummer_state *state = context->kummer;
    state->active = 1; state->phase = state->reason = 0;
    memset(&context->info, 0, sizeof(context->info));
    context->info.status = 1; context->info.model = 4;
    mpz_set_ui(context->factor, 0); atomic_store(&context->cancel, 0);
    return 0;
}

static int f2_kummer_unit(b4_f2_context *context, mpz_srcptr value,
                            unsigned reason) {
    if (!f2_unit(context, value)) return 0;
    context->kummer->reason = reason;
    return 1;
}

static int f2_kummer_units(b4_f2_context *context, mpz_srcptr *values,
                             const unsigned *reasons, unsigned count) {
    unsigned saturated = 0;
    for (unsigned i = 0; i < count; ++i) {
        if (!f2_kummer_unit(context, values[i], reasons[i])) continue;
        if (context->info.status == 3) return 1;
        saturated = reasons[i];
    }
    if (saturated) {
        context->info.status = 4; context->kummer->reason = saturated;
        return 1;
    }
    context->info.status = 1;
    return 0;
}

static int f2_kummer_inverse(b4_f2_context *context, mpz_ptr out,
                               mpz_srcptr value, unsigned known_unit) {
    unsigned first = !!(context->kummer->flags & F2_K_FIRST);
    if (!first && !known_unit && f2_kummer_unit(context, value, 1)) return 1;
    context->info.work += mpz_sizeinbase(context->math.arithmetic->n, 2) +
                           (first && !known_unit);
    if (mpz_invert(out, value, context->math.arithmetic->n)) return 0;
    if (known_unit || !f2_kummer_unit(context, value, 1)) context->info.status = 6;
    return 1;
}

static int f2_kummer_batch(b4_f2_context *context, unsigned count) {
    f2_kummer_state *state = context->kummer;
    f2_arithmetic *w = &context->math;
    mpz_srcptr values[4]; unsigned reasons[4];
    for (unsigned i = 0; i < count; ++i) { values[i] = state->denominators[i]; reasons[i] = 2; }
    if (f2_kummer_units(context, values, reasons, count)) return 1;
    context->info.work += 3 * count;
    mpz_set_ui(context->product, 1);
    for (unsigned i = 0; i < count; ++i) {
        mpz_set(context->prefixes[i], context->product);
        f2_multiply(w, context->product, context->product, state->denominators[i]);
    }
    if (f2_kummer_inverse(context, context->reciprocal, context->product,
                            !!(state->flags & F2_K_FIRST))) return 1;
    for (unsigned i = count; i-- > 0;) {
        f2_multiply(w, state->inverses[i], context->reciprocal, context->prefixes[i]);
        f2_multiply(w, context->reciprocal, context->reciprocal, state->denominators[i]);
    }
    return 0;
}

int b4_f2_kummer_begin(b4_f2_context *context, b4_f2_schedule *program,
                          b4_value n, b4_value coefficient, b4_value x,
                          b4_value z, b4_value root, unsigned flags) {
    if (!program || program->mixed || program->sparse || program->maximum != 1 ||
        !program->size || program->code[0] != 65 || flags & ~63u ||
        ((flags & F2_K_ROOT) && (flags & (F2_K_CD | F2_K_SQUARES))) ||
        !canonical(coefficient, 128) || !canonical(x, 128) ||
        !canonical(z, 128) || !canonical(root, 128)) return -1;
    for (size_t i = 1; i < program->size; ++i)
        if (program->code[i] != 64 && program->code[i] != 65) return -1;
    int status = f2_kummer_prepare(context, n);
    if (status) return status;
    f2_kummer_state *state = context->kummer;
    mpz_srcptr modulus = context->math.arithmetic->n;
    import_value(state->coefficient, coefficient); import_value(state->root, root);
    import_value(state->base.v[0], x); import_value(state->base.v[1], z);
    if (mpz_cmp(state->coefficient, modulus) >= 0 || mpz_cmp(state->root, modulus) >= 0 ||
        mpz_cmp(state->base.v[0], modulus) >= 0 || mpz_cmp(state->base.v[1], modulus) >= 0)
        return -1;
    state->program = program; atomic_fetch_add(&program->borrowers, 1);
    state->mode = 0; state->flags = flags; state->pc = 1;
    context->info.instructions = program->size - 1;
    context->info.work = 40 * (2 * (program->size - 1) + 1) + 64;
    return 0;
}

/* Preserve sums/differences in scratch0/1 for the subsequent fused addition. */
static void f2_kummer_double(b4_f2_context *context, const f2_point *point,
                               unsigned initial) {
    f2_kummer_state *state = context->kummer;
    f2_arithmetic *w = &context->math;
    mpz_t *s = w->scratch;
    mpz_ptr x = state->doubled.v[0], z = state->doubled.v[1];
    f2_sum(w, s[0], point->v[0], point->v[1]);
    f2_difference(w, s[1], point->v[0], point->v[1]);
    f2_multiply(w, s[2], s[0], s[0]);
    if ((state->flags & F2_K_CD) && initial &&
        (state->flags & F2_K_NATIVE_DOUBLE) && !mpz_cmp_ui(s[1], 1)) {
        f2_construction_shift(w, s[4], s[2], -1);
        f2_multiply(w, s[5], state->coefficient, s[4]);
        f2_construction_shift(w, s[5], s[5], 1);
        mpz_set(x, s[2]); f2_multiply(w, z, s[4], s[5]);
    } else {
        f2_multiply(w, s[3], s[1], s[1]);
        f2_difference(w, s[4], s[2], s[3]);
        if (state->flags & F2_K_CD) {
            f2_multiply(w, x, s[2], s[3]);
            f2_multiply(w, s[5], state->coefficient, s[4]);
            f2_sum(w, s[5], s[5], s[3]); f2_multiply(w, z, s[4], s[5]);
        } else if (state->flags & F2_K_SQUARES) {
            f2_multiply(w, s[5], s[2], s[2]);
            f2_multiply(w, s[6], s[3], s[3]);
            f2_multiply(w, s[7], s[4], s[4]);
            f2_sum(w, s[8], s[5], s[6]); f2_difference(w, z, s[8], s[7]);
            f2_multiply(w, s[8], state->coefficient, s[7]);
            f2_difference(w, s[8], s[5], s[8]); f2_scale(w, s[8], s[8], 2);
            f2_difference(w, x, s[8], z);
        } else if (state->flags & F2_K_ROOT) {
            f2_multiply(w, s[5], state->root, s[2]);
            f2_sum(w, s[6], s[5], s[3]); f2_difference(w, s[7], s[5], s[3]);
            f2_multiply(w, s[6], s[6], s[6]); f2_multiply(w, s[7], s[7], s[7]);
            f2_sum(w, s[8], s[6], s[7]); f2_difference(w, s[9], s[6], s[7]);
            f2_multiply(w, s[10], s[9], state->inverse_root);
            f2_multiply(w, s[11], s[9], state->root);
            f2_scale(w, s[8], s[8], 2); f2_difference(w, s[8], s[8], s[10]);
            f2_difference(w, x, s[8], s[11]); f2_difference(w, z, s[11], s[10]);
        } else {
            f2_multiply(w, s[5], state->coefficient, s[4]);
            f2_difference(w, s[5], s[2], s[5]);
            f2_multiply(w, x, s[4], s[5]); f2_multiply(w, z, s[2], s[3]);
        }
    }
    ++context->info.doubles;
}

static void f2_kummer_step(b4_f2_context *context, const f2_point *left,
                             const f2_point *right) {
    f2_kummer_state *state = context->kummer;
    f2_arithmetic *w = &context->math;
    mpz_t *s = w->scratch;
    f2_kummer_double(context, left, 0);
    f2_sum(w, s[2], right->v[0], right->v[1]);
    f2_difference(w, s[3], right->v[0], right->v[1]);
    f2_multiply(w, s[4], s[0], s[3]); f2_multiply(w, s[5], s[1], s[2]);
    if (state->flags & F2_K_CD) {
        f2_sum(w, s[6], s[4], s[5]); f2_difference(w, s[7], s[4], s[5]);
    } else {
        f2_difference(w, s[6], s[4], s[5]); f2_sum(w, s[7], s[4], s[5]);
    }
    f2_multiply(w, state->added.v[0], s[6], s[6]);
    if (mpz_cmp_ui(state->base.v[1], 1))
        f2_multiply(w, state->added.v[0], state->added.v[0], state->base.v[1]);
    f2_multiply(w, s[7], s[7], s[7]);
    f2_multiply(w, state->added.v[1], state->base.v[0], s[7]);
    ++context->info.additions;
}

static int f2_kummer_ladder(b4_f2_context *context) {
    f2_kummer_state *state = context->kummer;
    f2_arithmetic *w = &context->math;
    mpz_t *s = w->scratch;
    if (state->phase == 0) {
        if ((state->flags & F2_K_NORMALIZE) && mpz_cmp_ui(state->base.v[1], 1)) {
            if (f2_kummer_inverse(context, state->value[0], state->base.v[1], 0)) return 1;
            ++context->info.work;
            f2_multiply(w, state->base.v[0], state->base.v[0], state->value[0]);
            mpz_set_ui(state->base.v[1], 1);
        }
        if (state->flags & F2_K_ROOT) {
            mpz_gcd(s[18], state->root, w->arithmetic->n);
            f2_multiply(w, s[0], state->root, state->root);
            mpz_ui_sub(s[0], 1, s[0]);
            f2_multiply(w, s[0], s[0], state->coefficient);
            if (mpz_cmp_ui(s[18], 1) || mpz_cmp_ui(s[0], 1)) {
                context->info.status = 7; return 1;
            }
            if (f2_kummer_inverse(context, state->inverse_root, state->root, 1)) return 1;
        }
        state->phase = 1;
    } else if (state->phase == 1) {
        if (f2_guard_add(context, state->base.v[0]) ||
            f2_guard_add(context, state->base.v[1])) return 1;
        pair_set(state->left.v, state->base.v); state->phase = 2;
    } else if (state->phase == 2) {
        if (state->program->size > 1) {
            f2_kummer_double(context, &state->base, 1);
            pair_set(state->right.v, state->doubled.v);
            if (f2_guard_add(context, state->right.v[0]) ||
                f2_guard_add(context, state->right.v[1])) return 1;
        }
        state->phase = 3;
    } else if (state->phase == 3) {
        if (state->pc == state->program->size) { state->phase = 4; return 0; }
        unsigned bit = state->program->code[state->pc++] - 64;
        f2_kummer_step(context, bit ? &state->right : &state->left,
                         bit ? &state->left : &state->right);
        pair_set(state->left.v, bit ? state->added.v : state->doubled.v);
        pair_set(state->right.v, bit ? state->doubled.v : state->added.v);
        if (f2_guard_add(context, state->left.v[0]) ||
            f2_guard_add(context, state->left.v[1]) ||
            f2_guard_add(context, state->right.v[0]) ||
            f2_guard_add(context, state->right.v[1])) return 1;
    } else {
        if (f2_guard_flush(context)) return 1;
        context->info.status = 2; return 1;
    }
    return 0;
}

int b4_f2_cd_setup_begin(b4_f2_context *context, b4_value n,
                           unsigned long long parameter, unsigned inverse_first) {
    if (!parameter || parameter > (UINT64_C(1) << 32) || inverse_first > 1 ||
        !canonical(n, 48)) return -1;
    int status = f2_kummer_prepare(context, n);
    if (status) return status;
    context->kummer->mode = 1; context->kummer->parameter = parameter;
    context->kummer->flags = inverse_first ? F2_K_FIRST : 0;
    return 0;
}

int b4_f2_quotient_map_begin(b4_f2_context *context, b4_value n, b4_value d,
                               const b4_value *point, unsigned inverse_first) {
    if (!point || inverse_first > 1 || !canonical(d, 128)) return -1;
    for (unsigned i = 0; i < 4; ++i) if (!canonical(point[i], 128)) return -1;
    int status = f2_kummer_prepare(context, n);
    if (status) return status;
    f2_kummer_state *state = context->kummer;
    import_value(state->coefficient, d);
    if (mpz_cmp(state->coefficient, context->math.arithmetic->n) >= 0) return -1;
    for (unsigned i = 0; i < 4; ++i) {
        import_value(state->input.v[i], point[i]);
        if (mpz_cmp(state->input.v[i], context->math.arithmetic->n) >= 0) return -1;
    }
    /* Quotient sigma is source metadata copied by Python. Do not export a
     * previous Cd coefficient here, especially after moving to a smaller n. */
    mpz_set_ui(state->package[4], 0);
    state->mode = 2; state->flags = inverse_first ? F2_K_FIRST : 0;
    return 0;
}

static int f2_kummer_package_check(b4_f2_context *context, mpz_srcptr a) {
    f2_kummer_state *state = context->kummer;
    f2_arithmetic *w = &context->math;
    mpz_t *s = w->scratch, *p = state->package;
    f2_multiply(w, s[1], p[3], p[3]); f2_multiply(w, s[1], s[1], p[1]);
    f2_construction_cube(w, s[2], p[2]); f2_difference(w, s[1], s[1], s[2]);
    f2_multiply(w, s[2], p[2], p[2]); f2_multiply(w, s[2], s[2], a);
    f2_difference(w, s[1], s[1], s[2]); f2_difference(w, s[1], s[1], p[2]);
    if (mpz_sgn(s[1])) { context->info.status = 6; return 1; }
    return 0;
}

static int f2_kummer_cd_setup(b4_f2_context *context) {
    f2_kummer_state *state = context->kummer;
    f2_arithmetic *w = &context->math;
    mpz_t *s = w->scratch, *v = state->value, *p = state->package;
    if (state->phase == 0) {
        mpz_set_ui(s[0], 2);
        if (f2_kummer_unit(context, s[0], 3)) return 1;
        context->info.work += 32;
        mpz_set_ui(v[0], state->parameter); f2_reduce(w, v[0]);
        f2_construction_shift(w, v[1], v[0], 1);
        f2_construction_shift(w, v[2], v[1], 1);
        f2_multiply(w, v[3], v[0], v[1]);
        f2_multiply(w, v[3], v[3], v[1]); f2_multiply(w, v[3], v[3], v[2]);
        f2_scale(w, v[4], v[3], 16);
        mpz_ui_sub(s[0], 1, v[4]); f2_reduce(w, s[0]);
        mpz_srcptr values[] = {v[3], s[0]}; unsigned reasons[] = {4, 5};
        if (f2_kummer_units(context, values, reasons, 2)) return 1;
        mpz_set(state->denominators[0], v[0]); mpz_set(state->denominators[1], v[4]);
        state->phase = 1;
    } else if (state->phase == 1) {
        if (f2_kummer_batch(context, 2)) return 1;
        state->phase = 2;
    } else {
        mpz_set(p[0], state->inverses[1]); mpz_set(p[1], p[0]); mpz_set(p[4], v[3]);
        f2_multiply(w, p[2], v[1], state->inverses[0]);
        f2_scale(w, s[0], v[1], 2); f2_construction_shift(w, s[0], s[0], 1);
        f2_scale(w, s[0], s[0], 2); f2_multiply(w, p[3], s[0], p[2]);
        f2_scale(w, v[5], p[0], 4); f2_construction_shift(w, v[5], v[5], -2);
        if (f2_kummer_package_check(context, v[5])) return 1;
        mpz_set(p[5], v[1]); mpz_set(p[6], v[0]);
        context->info.status = 2; return 1;
    }
    return 0;
}

static int f2_kummer_quotient_map(b4_f2_context *context) {
    f2_kummer_state *state = context->kummer;
    f2_arithmetic *w = &context->math;
    mpz_t *s = w->scratch, *v = state->value, *p = state->package;
    f2_point *point = &state->input;
    if (state->phase == 0) {
        context->info.work += 32;
        f2_multiply(w, v[0], point->v[3], point->v[3]);
        f2_multiply(w, v[1], point->v[2], point->v[2]);
        f2_multiply(w, state->denominators[0], state->coefficient, v[0]);
        f2_multiply(w, s[0], state->coefficient, state->coefficient);
        f2_multiply(w, s[0], s[0], v[0]);
        f2_multiply(w, state->denominators[1], s[0], point->v[3]);
        mpz_set(state->denominators[2], v[1]);
        mpz_set(state->denominators[3], state->coefficient);
        state->phase = 1;
    } else if (state->phase == 1) {
        if (f2_kummer_batch(context, 4)) return 1;
        state->phase = 2;
    } else if (state->phase == 2) {
        f2_multiply(w, p[2], v[1], state->inverses[0]);
        f2_multiply(w, s[0], point->v[0], point->v[0]);
        f2_multiply(w, s[1], point->v[1], point->v[1]);
        f2_sum(w, s[0], s[0], s[1]); mpz_neg(s[0], s[0]);
        f2_multiply(w, s[0], point->v[2], s[0]);
        f2_multiply(w, p[3], s[0], state->inverses[1]);
        mpz_set(p[1], state->coefficient);
        f2_construction_shift(w, p[0], state->inverses[3], 1);
        f2_scale(w, v[5], p[0], 4); f2_construction_shift(w, v[5], v[5], -2);
        f2_construction_shift(w, s[0], v[5], -2);
        f2_construction_shift(w, s[1], v[5], 2);
        mpz_srcptr values[] = {s[0], s[1]}; unsigned reasons[] = {6, 7};
        if (f2_kummer_units(context, values, reasons, 2)) return 1;
        state->phase = 3;
    } else {
        if (f2_kummer_package_check(context, v[5])) return 1;
        f2_multiply(w, state->base.v[0], p[1], v[0]);
        f2_multiply(w, state->base.v[0], state->base.v[0], state->inverses[2]);
        mpz_set_ui(state->base.v[1], 1);
        f2_multiply(w, s[0], p[2], state->base.v[0]);
        if (mpz_cmp_ui(s[0], 1)) { context->info.status = 6; return 1; }
        mpz_neg(state->coefficient, state->inverses[3]); f2_reduce(w, state->coefficient);
        mpz_set(p[5], p[2]); mpz_set_ui(p[6], 1);
        context->info.status = 2; return 1;
    }
    return 0;
}

static int f2_kummer_action(b4_f2_context *context) {
    ++context->info.position;
    if (context->kummer->mode == 1) return f2_kummer_cd_setup(context);
    if (context->kummer->mode == 2) return f2_kummer_quotient_map(context);
    return f2_kummer_ladder(context);
}

int b4_f2_kummer_get(const b4_f2_context *context, unsigned field, b4_atom *out) {
    if (!f2_kummer_active(context) || !out || field > 14) return -1;
    if (field == 4) {
        if (context->info.status != 3) return -1;
        export_value(out->data, &out->size, context->factor); return 0;
    }
    if (context->info.status != 2) return -1;
    const f2_kummer_state *state = context->kummer;
    if (field < 4) {
        if (state->mode) return -1;
        unsigned index = field & 1;
        if (field >= 2 && !(state->flags & F2_K_CD)) index = 1 - index;
        export_value(out->data, &out->size, state->left.v[index]);
    } else if (field < 12) {
        if (!state->mode) return -1;
        export_value(out->data, &out->size, state->package[field - 5]);
    } else {
        if (state->mode != 2) return -1;
        export_value(out->data, &out->size,
                     field == 12 ? state->coefficient : state->base.v[field - 13]);
    }
    return 0;
}

unsigned b4_f2_kummer_reason(const b4_f2_context *context) {
    return context && context->kummer ? context->kummer->reason : 0;
}
