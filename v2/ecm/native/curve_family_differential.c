/* Exact residual-power batches. Reuse whole-native ECM's independently
 * checked compact certificates and Montgomery primitives; cubic
 * alpha/beta stay distinct. */
struct ecm_curve_family_differential_program {
    ecm_curve_unit units[16];
    size_t count;
    atomic_uint borrowers;
};

enum { FD_FAST_START, FD_FAST_RUN, FD_FAST_CHECK, FD_RECOVER_START,
       FD_STRICT_RUN, FD_STRICT_DONE, FD_LADDER_START, FD_LADDER_RUN,
       FD_LADDER_CHECK };

struct curve_family_differential_state {
    ecm_curve_family_differential_program *program;
    mpz_t alpha, beta, original[2], current[2], unit_saved[2], strict_saved[2];
    unsigned active, cubic, pooled, replayed, mode, unit_mode, strict_phase;
    unsigned strict_success;
    size_t entry, opcode;
    uint64_t remaining, scalar;
    long bit;
    const ecm_record *record;
};

unsigned ecm_curve_family_differential_abi(void) { return 1; }
unsigned ecm_curve_family_ladder_replay_abi(void) { return 1; }

static unsigned curve_family_differential_prime(uint64_t n) {
    if (n < 2 || n > UINT32_MAX || (n != 2 && !(n & 1))) return 0;
    for (uint64_t d = 3; d * d <= n; d += 2) if (!(n % d)) return 0;
    return 1;
}

int ecm_curve_family_differential_program_destroy(ecm_curve_family_differential_program *program) {
    if (!program) return 0;
    if (atomic_load(&program->borrowers)) return -1;
    for (size_t i = 0; i < program->count; ++i) {
        free((void *)program->units[i].fast.code);
        free((void *)program->units[i].fast.masks);
        free((void *)program->units[i].unit.code);
        free((void *)program->units[i].unit.masks);
    }
    free(program);
    return 0;
}

int ecm_curve_family_differential_program_create(ecm_curve_family_differential_program **out,
                                        const ecm_curve_unit *units, size_t count) {
    if (!out) return -1;
    *out = NULL;
    if (!units || !count || count > 16) return -1;
    for (size_t i = 0; i < count; ++i) {
        const ecm_curve_unit *unit = units + i;
        if (!curve_family_differential_prime(unit->prime) || unit->power > UINT32_MAX ||
            unit->power < unit->prime) return -1;
        uint64_t remaining = unit->power;
        while (remaining > 1 && !(remaining % unit->prime)) remaining /= unit->prime;
        if (remaining != 1 || !frontier_valid(&unit->fast, unit->power) ||
            !frontier_valid(&unit->unit, unit->prime)) return -1;
    }
    ecm_curve_family_differential_program *program = calloc(1, sizeof(*program));
    if (!program) return -2;
    atomic_init(&program->borrowers, 0); program->count = count;
    for (size_t i = 0; i < count; ++i) {
        program->units[i].prime = units[i].prime;
        program->units[i].power = units[i].power;
        if (record_copy(&program->units[i].fast, &units[i].fast) ||
            record_copy(&program->units[i].unit, &units[i].unit)) {
            ecm_curve_family_differential_program_destroy(program); return -2;
        }
    }
    *out = program;
    return 0;
}

static int curve_family_differential_active(const ecm_curve_family_context *context) {
    return context && context->differential && context->differential->active;
}

static void curve_family_differential_abort(ecm_curve_family_context *context) {
    if (!context || !context->differential) return;
    curve_family_differential_state *state = context->differential;
    if (state->program) atomic_fetch_sub(&state->program->borrowers, 1);
    state->program = NULL; state->active = 0;
}

static void curve_family_differential_free(ecm_curve_family_context *context) {
    if (!context->differential) return;
    curve_family_differential_abort(context);
    curve_family_differential_state *state = context->differential;
    mpz_clears(state->alpha, state->beta, NULL);
    for (unsigned i = 0; i < 2; ++i)
        mpz_clears(state->original[i], state->current[i], state->unit_saved[i],
                   state->strict_saved[i], NULL);
    free(state); context->differential = NULL;
}

static int curve_family_differential_allocate(ecm_curve_family_context *context) {
    if (context->differential) return 0;
    curve_family_differential_state *state = calloc(1, sizeof(*state));
    if (!state) return -2;
    mpz_inits(state->alpha, state->beta, NULL);
    for (unsigned i = 0; i < 2; ++i)
        mpz_inits(state->original[i], state->current[i], state->unit_saved[i],
                   state->strict_saved[i], NULL);
    context->differential = state;
    return 0;
}

int ecm_curve_family_differential_begin(ecm_curve_family_context *context,
                               ecm_curve_family_differential_program *program, ecm_value n,
                               ecm_value x, ecm_value z, ecm_value alpha,
                               ecm_value beta, unsigned cubic, unsigned pooled) {
    if (!context || !program || context->info.status == 1 ||
        ecm_ready(context->math.arithmetic) || cubic > 1 || pooled > 2 ||
        (pooled == 2 && cubic) ||
        !canonical(n, 128) || !canonical(x, 128) || !canonical(z, 128) ||
        !canonical(alpha, 128) || !canonical(beta, 128)) return -1;
    if (curve_family_differential_allocate(context)) return -2;
    ecm_curve_family_abort(context);
    curve_family_differential_state *state = context->differential;
    ecm_context *c = context->math.arithmetic;
    import_value(c->n, n); import_value(c->a24, alpha);
    import_value(state->alpha, alpha); import_value(state->beta, beta);
    import_value(state->original[0], x); import_value(state->original[1], z);
    if (mpz_cmp_ui(c->n, 3) < 0 || !mpz_odd_p(c->n) ||
        mpz_cmp(state->alpha, c->n) >= 0 || mpz_cmp(state->beta, c->n) >= 0 ||
        mpz_cmp(state->original[0], c->n) >= 0 ||
        mpz_cmp(state->original[1], c->n) >= 0 ||
        (!mpz_sgn(state->original[0]) && !mpz_sgn(state->original[1])) ||
        (!cubic && mpz_cmp_ui(state->beta, 1))) return -1;
    c->modulus_size = c->a24_size = 0;
    state->active = 1; state->program = program;
    atomic_fetch_add(&program->borrowers, 1);
    state->cubic = cubic; state->pooled = pooled == 1;
    state->replayed = pooled != 1;
    state->entry = 0;
    state->mode = pooled == 2 ? FD_LADDER_START :
                     pooled ? FD_FAST_START : FD_RECOVER_START;
    state->unit_mode = pooled == 1;
    pair_set(state->current, state->original);
    state->remaining = program->units[0].power;
    mpz_set_ui(context->product, 1); mpz_set_ui(context->factor, 0);
    memset(&context->info, 0, sizeof(context->info));
    context->info.status = 1; context->info.model = 2 + cubic;
    atomic_store(&context->cancel, 0);
    return 0;
}

/* Cubic coordinates satisfy y^2=x(x^2+alpha*x+beta), with no assumed
 * square root of beta. Stage outputs before overwriting aliased registers. */
static void curve_family_differential_double(ecm_curve_family_context *context, unsigned dest,
                                     unsigned source, unsigned fast) {
    curve_family_differential_state *state = context->differential;
    ecm_context *c = context->math.arithmetic;
    context->info.work += 16 * (fast + state->cubic);
    ++context->info.doubles;
    if (!state->cubic) { doubling(c, dest, source); return; }
    curve_family_arithmetic *w = &context->math;
    mpz_t *s = w->scratch;
    curve_family_multiply(w, s[0], c->x[source], c->x[source]);
    curve_family_multiply(w, s[1], c->z[source], c->z[source]);
    curve_family_multiply(w, s[1], s[1], state->beta);
    curve_family_multiply(w, s[2], c->x[source], c->z[source]);
    curve_family_difference(w, s[3], s[0], s[1]); curve_family_multiply(w, s[20], s[3], s[3]);
    curve_family_multiply(w, s[3], state->alpha, s[2]);
    curve_family_sum(w, s[3], s[3], s[0]); curve_family_sum(w, s[3], s[3], s[1]);
    curve_family_multiply(w, s[21], s[2], s[3]); curve_family_scale(w, s[21], s[21], 4);
    mpz_set(c->x[dest], s[20]); mpz_set(c->z[dest], s[21]);
}

static void curve_family_differential_add(ecm_curve_family_context *context, unsigned dest,
                                  unsigned left, unsigned right,
                                  unsigned difference, unsigned fast) {
    curve_family_differential_state *state = context->differential;
    ecm_context *c = context->math.arithmetic;
    context->info.work += 16 * (fast + state->cubic);
    ++context->info.additions;
    if (!state->cubic) { addition(c, dest, left, right, difference); return; }
    curve_family_arithmetic *w = &context->math;
    mpz_t *s = w->scratch;
    curve_family_multiply(w, s[0], c->x[left], c->z[right]);
    curve_family_multiply(w, s[1], c->x[right], c->z[left]);
    curve_family_difference(w, s[0], s[0], s[1]);
    curve_family_multiply(w, s[1], c->z[left], c->z[right]);
    curve_family_multiply(w, s[1], s[1], state->beta);
    curve_family_multiply(w, s[2], c->x[left], c->x[right]);
    curve_family_difference(w, s[1], s[2], s[1]);
    curve_family_multiply(w, s[0], s[0], s[0]); curve_family_multiply(w, s[1], s[1], s[1]);
    curve_family_multiply(w, s[20], c->z[difference], s[1]);
    curve_family_multiply(w, s[21], c->x[difference], s[0]);
    mpz_set(c->x[dest], s[20]); mpz_set(c->z[dest], s[21]);
}

static void curve_family_differential_guard(ecm_curve_family_context *context, unsigned slot,
                                    unsigned mask) {
    ecm_context *c = context->math.arithmetic;
    if (mask & 1) modular_product(c, context->product, context->product, c->x[slot]);
    if (mask & 2) modular_product(c, context->product, context->product, c->z[slot]);
}

/* Match _check_point's Z-first then X ordering, including saturated Z. */
static unsigned curve_family_differential_check(ecm_curve_family_context *context, unsigned slot) {
    ecm_context *c = context->math.arithmetic;
    mpz_ptr divisor = context->math.scratch[18];
    mpz_gcd(divisor, c->z[slot], c->n);
    if (mpz_cmp_ui(divisor, 1) && mpz_cmp(divisor, c->n)) goto factor;
    unsigned saturated = !mpz_cmp(divisor, c->n);
    mpz_gcd(divisor, c->x[slot], c->n);
    if (mpz_cmp_ui(divisor, 1) && mpz_cmp(divisor, c->n)) goto factor;
    return saturated && !mpz_cmp(divisor, c->n) ? 2 : 0;
factor:
    mpz_set(context->factor, divisor); context->info.status = 3;
    return 1;
}

static void curve_family_differential_strict_finish(ecm_curve_family_context *context,
                                            unsigned success, unsigned slot) {
    curve_family_differential_state *state = context->differential;
    state->strict_success = success;
    if (success) save_pair(context->math.arithmetic, state->current, slot);
    state->mode = FD_STRICT_DONE;
}

static void curve_family_differential_strict(ecm_curve_family_context *context) {
    curve_family_differential_state *state = context->differential;
    ecm_context *c = context->math.arithmetic;
    if (state->strict_phase == 1) {
        unsigned checked = curve_family_differential_check(context, 0);
        if (checked == 1) return;
        state->strict_phase = !checked && mpz_sgn(c->x[0]) && mpz_sgn(c->z[0]) ? 2 : 3;
    } else if (state->strict_phase == 2) {
        if (state->opcode == state->record->code_size) {
            curve_family_differential_strict_finish(context, 1, state->record->output);
            return;
        }
        const unsigned char *op = state->record->code + state->opcode;
        if (op[3] != 255 && (!mpz_sgn(c->x[op[3]]) || !mpz_sgn(c->z[op[3]]))) {
            state->strict_phase = 3; return;
        }
        if (op[3] == 255) curve_family_differential_double(context, op[0], op[1], 0);
        else curve_family_differential_add(context, op[0], op[1], op[2], op[3], 0);
        unsigned checked = curve_family_differential_check(context, op[0]);
        if (checked == 1) return;
        if (checked == 2) state->strict_phase = 3;
        else state->opcode += 4;
    } else if (state->strict_phase == 3) {
        load_pair(c, 0, state->strict_saved); load_pair(c, 1, state->strict_saved);
        if (!mpz_sgn(c->z[0]) || (!mpz_sgn(c->x[0]) && !(state->scalar & 1))) {
            mpz_set_ui(c->x[1], 1); mpz_set_ui(c->z[1], 0);
            curve_family_differential_strict_finish(context, 1, 1);
        } else if (!mpz_sgn(c->x[0]) || state->scalar == 1) {
            curve_family_differential_strict_finish(context, 1, 1);
        } else {
            curve_family_differential_double(context, 2, 0, 0);
            unsigned checked = curve_family_differential_check(context, 2);
            if (checked == 1) return;
            if (checked == 2) curve_family_differential_strict_finish(context, 0, 0);
            else { state->bit = (long)bits64(state->scalar) - 2; state->strict_phase = 4; }
        }
    } else if (state->strict_phase == 4) {
        curve_family_differential_add(context, 3, 1, 2, 0, 0);
        unsigned checked = curve_family_differential_check(context, 3);
        if (checked == 1) return;
        if (checked == 2) curve_family_differential_strict_finish(context, 0, 0);
        else state->strict_phase = 5;
    } else {
        unsigned bit = (unsigned)((state->scalar >> state->bit) & 1);
        curve_family_differential_double(context, 4, bit ? 2 : 1, 0);
        unsigned checked = curve_family_differential_check(context, 4);
        if (checked == 1) return;
        if (checked == 2) curve_family_differential_strict_finish(context, 0, 0);
        else {
            mpz_set(c->x[1], c->x[bit ? 3 : 4]); mpz_set(c->z[1], c->z[bit ? 3 : 4]);
            mpz_set(c->x[2], c->x[bit ? 4 : 3]); mpz_set(c->z[2], c->z[bit ? 4 : 3]);
            if (--state->bit < 0) curve_family_differential_strict_finish(context, 1, 1);
            else state->strict_phase = 4;
        }
    }
}

static int curve_family_differential_action(ecm_curve_family_context *context) {
    curve_family_differential_state *state = context->differential;
    ecm_context *c = context->math.arithmetic;
    ++context->info.position;
    if (state->mode == FD_LADDER_START) {
        if (state->entry == state->program->count) {
            context->info.status = 2;
            return 1;
        }
        state->scalar = state->program->units[state->entry].prime;
        context->info.work += bits64(state->scalar) + 1;
        load_pair(c, 0, state->current); load_pair(c, 1, state->current);
        if (!mpz_sgn(c->z[0])) {
            /* Match core.scalar_multiply's canonical infinity fast path. */
            mpz_set_ui(c->x[1], 1); mpz_set_ui(c->z[1], 0);
            state->mode = FD_LADDER_CHECK;
        } else {
            /* X=0 is deliberately not special-cased. The original binary
             * polynomials execute without intermediate X/Z observations. */
            curve_family_differential_double(context, 2, 0, 0);
            state->bit = (long)bits64(state->scalar) - 2;
            state->mode = FD_LADDER_RUN;
        }
    } else if (state->mode == FD_LADDER_RUN) {
        unsigned bit = (unsigned)((state->scalar >> state->bit) & 1);
        ladder_bit(c, bit ? 2 : 1, bit ? 1 : 2);
        ++context->info.doubles; ++context->info.additions;
        if (--state->bit < 0) state->mode = FD_LADDER_CHECK;
    } else if (state->mode == FD_LADDER_CHECK) {
        save_pair(c, state->current, 1);
        ++context->info.work;
        mpz_gcd(context->math.scratch[18], state->current[1], c->n);
        if (mpz_cmp_ui(context->math.scratch[18], 1)) {
            if (mpz_cmp(context->math.scratch[18], c->n)) {
                mpz_set(context->factor, context->math.scratch[18]);
                context->info.status = 3;
            } else context->info.status = 4;
        } else {
            state->remaining /= state->program->units[state->entry].prime;
            if (state->remaining == 1) {
                ++state->entry;
                if (state->entry < state->program->count)
                    state->remaining = state->program->units[state->entry].power;
            }
            state->mode = FD_LADDER_START;
        }
    } else if (state->mode == FD_FAST_START) {
        state->record = &state->program->units[state->entry].fast;
        load_pair(c, 0, state->current); state->opcode = 0;
        curve_family_differential_guard(context, 0, state->record->masks[0]);
        state->mode = FD_FAST_RUN;
    } else if (state->mode == FD_FAST_RUN) {
        if (state->opcode == state->record->code_size) {
            save_pair(c, state->current, state->record->output);
            state->mode = ++state->entry == state->program->count ? FD_FAST_CHECK : FD_FAST_START;
        } else {
            const unsigned char *op = state->record->code + state->opcode;
            if (op[3] == 255) curve_family_differential_double(context, op[0], op[1], 1);
            else curve_family_differential_add(context, op[0], op[1], op[2], op[3], 1);
            curve_family_differential_guard(context, op[0], state->record->masks[state->opcode / 4 + 1]);
            state->opcode += 4;
        }
    } else if (state->mode == FD_FAST_CHECK) {
        context->info.work += 2;
        modular_product(c, context->product, context->product, state->current[0]);
        modular_product(c, context->product, context->product, state->current[1]);
        mpz_gcd(context->math.scratch[18], context->product, c->n);
        if (!mpz_cmp_ui(context->math.scratch[18], 1)) context->info.status = 2;
        else {
            pair_set(state->current, state->original);
            state->entry = 0; state->remaining = state->program->units[0].power;
            state->replayed = state->unit_mode = 1; state->mode = FD_RECOVER_START;
        }
    } else if (state->mode == FD_RECOVER_START) {
        if (state->entry == state->program->count) context->info.status = 2;
        else {
            const ecm_curve_unit *unit = state->program->units + state->entry;
            if (!state->unit_mode) pair_set(state->unit_saved, state->current);
            state->record = state->unit_mode ? &unit->unit : &unit->fast;
            state->scalar = state->unit_mode ? unit->prime : unit->power;
            pair_set(state->strict_saved, state->current);
            load_pair(c, 0, state->current);
            state->strict_phase = 1; state->opcode = 0;
            context->info.work += 8 * state->record->code_size + 32 * bits64(state->scalar) + 16;
            state->mode = FD_STRICT_RUN;
        }
    } else if (state->mode == FD_STRICT_RUN) curve_family_differential_strict(context);
    else if (state->mode == FD_STRICT_DONE) {
        mpz_gcd(context->math.scratch[18], state->current[1], c->n);
        unsigned unit_z = !mpz_cmp_ui(context->math.scratch[18], 1);
        if (!state->unit_mode) {
            if (state->strict_success && unit_z) ++state->entry;
            else {
                pair_set(state->current, state->unit_saved); state->unit_mode = 1;
                state->remaining = state->program->units[state->entry].power;
            }
        } else if (!state->strict_success || !unit_z) context->info.status = 4;
        else {
            state->remaining /= state->program->units[state->entry].prime;
            if (state->remaining == 1) {
                ++state->entry; state->unit_mode = state->pooled;
                if (state->entry < state->program->count)
                    state->remaining = state->program->units[state->entry].power;
            }
        }
        state->mode = FD_RECOVER_START;
    } else context->info.status = 6;
    return context->info.status != 1;
}

int ecm_curve_family_differential_get(const ecm_curve_family_context *context, unsigned field,
                             ecm_atom *out) {
    if (!curve_family_differential_active(context) || !out || field > 2) return -1;
    if ((field == 2 && context->info.status != 3) ||
        (field != 2 && context->info.status != 2)) return -1;
    export_value(out->data, &out->size,
                 field == 2 ? context->factor : context->differential->current[field]);
    return 0;
}

unsigned ecm_curve_family_differential_replayed(const ecm_curve_family_context *context) {
    return context && context->differential ? context->differential->replayed : 0;
}
