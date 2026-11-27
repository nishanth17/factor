/* Existing v4 Edwards schedules, streamed without a whole-stage SSA graph.
 * Included after the feature-specific full-point scratch/guard primitives.
 */
#define F2_SCHEDULE_BITS 512000u
#define F2_SCHEDULE_RESULT 32u
#define F2_SCHEDULE_TWICE 33u
#define F2_SCHEDULE_BASE 34u
#define F2_S_SEED 1u
#define F2_S_READD 2u
#define F2_S_NORMALIZED 4u
#define F2_S_POOLED 8u
#define F2_S_TRUSTED 16u
#define F2_S_DIRECT 32u
#define F2_S_COEFFICIENT_FREE 64u
#define F2_S_TRIPLING 128u
#define F2_S_REUSE_CHART 256u
#define F2_S_INVERSE_FIRST 512u

struct b4_f2_schedule {
    mpz_t scalar;
    unsigned char *code;
    size_t size, bits;
    unsigned maximum, mixed, sparse;
    unsigned long long actions;
    atomic_uint borrowers;
};

struct f2_scheduled_state {
    b4_f2_schedule *program;
    mpz_t mapped[2];
    size_t pc, remaining;
    unsigned flags, phase, table_count, table_index, first;
    unsigned run, addition, map_ready;
    int digit;
};

unsigned b4_f2_scheduled_abi(void) { return 1; }

/* Binary verification uses an independent low-to-high carry conversion.
 * It never performs a growing multiprecision shift for every scalar bit.
 * The signed carry stays in [-maximum,maximum]; at most six final bits remain.
 */
static int f2_schedule_binary(b4_f2_schedule *program) {
    unsigned maximum = program->maximum, small = 0;
    size_t bits = 0, additions = 0;
    size_t width = program->sparse ? 3 : 1;
    if (program->sparse && program->size % 3) return -1;
    for (size_t pc = 0; pc < program->size; pc += width) {
        unsigned run = program->sparse ? f2_u16(program->code + pc) : 1;
        int digit = (int)program->code[pc + width - 1] - 64;
        if (!run || digit < -(int)maximum || digit > (int)maximum ||
            (digit && !(digit & 1)) || (!bits && (run != 1 || digit <= 0)))
            return -1;
        if (bits + run > F2_SCHEDULE_BITS + 1u) return -1;
        bits += run; additions += !!digit;
        for (unsigned i = 0; small <= maximum && i < run; ++i) {
            int next = 2 * (int)small + (i + 1 == run ? digit : 0);
            if (next <= 0) return -1;
            small = (unsigned)next;
        }
    }
    if (bits + additions != program->actions) return -1;
    size_t capacity = (bits + 13) / 8;
    unsigned char *value = calloc(capacity, 1);
    if (!value) return -2;
    size_t position = 0;
    int carry = 0;
    for (size_t pc = program->size; pc; ) {
        pc -= width;
        unsigned run = program->sparse ? f2_u16(program->code + pc) : 1;
        int digit = (int)program->code[pc + width - 1] - 64;
        for (unsigned i = 0; i < run; ++i) {
            int sum = carry + (i ? 0 : digit);
            unsigned bit = (unsigned)sum & 1u;
            value[position / 8] |= (unsigned char)(bit << (position % 8));
            ++position;
            carry = (sum - (int)bit) / 2;
        }
    }
    int status = 0;
    if (carry < 0) status = -1;
    while (!status && carry) {
        if (position >= 8 * capacity) { status = -1; break; }
        value[position / 8] |= (unsigned char)((carry & 1) << (position % 8));
        ++position; carry /= 2;
    }
    mpz_t reconstructed;
    mpz_init(reconstructed);
    mpz_import(reconstructed, capacity, -1, 1, 0, 0, value);
    if (mpz_cmp(reconstructed, program->scalar)) status = -1;
    mpz_clear(reconstructed); free(value);
    program->bits = bits;
    return status;
}

/* Mixed Horner steps are composed into 56-bit affine transforms. Each signed
 * correction follows a multiplication, proving strictly positive prefixes.
 * This bounds temporary integer size without interpreting a native point.
 */
static int f2_schedule_mixed(b4_f2_schedule *program) {
    _Static_assert(sizeof(unsigned long) >= 8, "scheduled proofs need 64-bit GMP words");
    if (program->sparse || program->maximum != 1 || !program->size ||
        program->code[0] != 4 || program->size > 2u * F2_SCHEDULE_BITS + 1u)
        return -1;
    mpz_t value;
    mpz_init(value);
    uint64_t multiplier = 1;
    int64_t offset = 0;
    unsigned previous = 0;
    unsigned long long actions = 0;
    int status = 0;
    for (size_t pc = 0; pc < program->size; ++pc) {
        unsigned operation = program->code[pc], base;
        int digit;
        if (operation == 2 || operation == 3) { base = operation; digit = 0; }
        else if ((operation == 4 || operation == 5) &&
                 (!pc || previous == 2 || previous == 3)) {
            base = 1; digit = operation == 4 ? 1 : -1;
        } else { status = -1; break; }
        if (multiplier * base > (UINT64_C(1) << 56)) {
            mpz_mul_ui(value, value, (unsigned long)multiplier);
            if (offset >= 0) mpz_add_ui(value, value, (unsigned long)offset);
            else mpz_sub_ui(value, value, (unsigned long)-offset);
            if (mpz_sgn(value) <= 0 ||
                mpz_sizeinbase(value, 2) > F2_SCHEDULE_BITS + 6u) {
                status = -1; break;
            }
            multiplier = 1; offset = 0;
        }
        multiplier *= base;
        offset = (int64_t)base * offset + digit;
        actions += operation == 3 ? 3 : 1;
        previous = operation;
    }
    mpz_mul_ui(value, value, (unsigned long)multiplier);
    if (offset >= 0) mpz_add_ui(value, value, (unsigned long)offset);
    else mpz_sub_ui(value, value, (unsigned long)-offset);
    if (actions != program->actions || mpz_cmp(value, program->scalar)) status = -1;
    mpz_clear(value);
    return status;
}

int b4_f2_schedule_create(b4_f2_schedule **out, b4_value scalar,
                            const unsigned char *code, size_t size,
                            unsigned maximum, unsigned mixed, unsigned sparse,
                            unsigned long long actions) {
    if (!out) return -1;
    *out = NULL;
    if (!canonical(scalar, F2_SCHEDULE_BITS / 8) || !code || !size ||
        size > 3u * (F2_SCHEDULE_BITS + 1u) || !maximum || maximum > 63 ||
        !(maximum & 1) || mixed > 1 || sparse > 1 || !actions ||
        actions > 3u * (F2_SCHEDULE_BITS + 1u)) return -1;
    b4_f2_schedule *program = calloc(1, sizeof(*program));
    if (!program) return -2;
    mpz_init(program->scalar);
    import_value(program->scalar, scalar);
    if (mpz_sgn(program->scalar) <= 0 ||
        mpz_sizeinbase(program->scalar, 2) > F2_SCHEDULE_BITS) {
        mpz_clear(program->scalar); free(program); return -1;
    }
    program->code = malloc(size);
    if (!program->code) { mpz_clear(program->scalar); free(program); return -2; }
    memcpy(program->code, code, size);
    program->size = size; program->maximum = maximum;
    program->mixed = mixed; program->sparse = sparse; program->actions = actions;
    int status = mixed ? f2_schedule_mixed(program) : f2_schedule_binary(program);
    if (status) {
        mpz_clear(program->scalar); free(program->code); free(program);
        return status;
    }
    atomic_init(&program->borrowers, 0);
    *out = program;
    return 0;
}

int b4_f2_schedule_destroy(b4_f2_schedule *program) {
    if (!program) return 0;
    if (atomic_load(&program->borrowers)) return -1;
    mpz_clear(program->scalar); free(program->code); free(program);
    return 0;
}

static int f2_scheduled_active(const b4_f2_context *context) {
    return context && context->scheduled && context->scheduled->program;
}

static void f2_scheduled_abort(b4_f2_context *context) {
    if (!context || !context->scheduled) return;
    if (context->scheduled->program)
        atomic_fetch_sub(&context->scheduled->program->borrowers, 1);
    context->scheduled->program = NULL;
}

static void f2_scheduled_free(b4_f2_context *context) {
    if (!context->scheduled) return;
    f2_scheduled_abort(context);
    mpz_clears(context->scheduled->mapped[0], context->scheduled->mapped[1], NULL);
    free(context->scheduled);
    context->scheduled = NULL;
}

static void f2_scheduled_cache(f2_arithmetic *w, f2_point *point,
                                unsigned coefficient_free) {
    f2_difference(w, point->cached[0], point->v[1], point->v[0]);
    f2_sum(w, point->cached[1], point->v[1], point->v[0]);
    if (coefficient_free) f2_scale(w, point->cached[2], point->v[3], 2);
    else {
        f2_multiply(w, point->cached[2], w->d, point->v[3]);
        f2_scale(w, point->cached[2], point->cached[2], 2);
    }
    f2_scale(w, point->cached[3], point->v[2], 2);
    point->cached_ready = 1;
}

/* E,F,G,H occupy 4..7. These are the v4 HWCD-3/HWCD-4 completed laws,
 * distinct from the v5 general-a HWCD-1/HWCD-2 laws and their output scale.
 */
static void f2_scheduled_completed(f2_arithmetic *w, const f2_point *left,
                                    const f2_point *right, unsigned negative,
                                    unsigned normalized, unsigned coefficient_free) {
    mpz_t *s = w->scratch;
    mpz_srcptr minus = right->cached[negative ? 1 : 0];
    mpz_srcptr plus = right->cached[negative ? 0 : 1];
    f2_difference(w, s[8], left->v[1], left->v[0]);
    f2_sum(w, s[9], left->v[1], left->v[0]);
    f2_multiply(w, s[0], s[8], coefficient_free ? plus : minus);
    f2_multiply(w, s[1], s[9], coefficient_free ? minus : plus);
    f2_multiply(w, s[2], left->v[coefficient_free ? 2 : 3], right->cached[2]);
    if (negative) { mpz_neg(s[2], s[2]); f2_reduce(w, s[2]); }
    if (normalized) f2_scale(w, s[3], left->v[coefficient_free ? 3 : 2], 2);
    else f2_multiply(w, s[3], left->v[coefficient_free ? 3 : 2], right->cached[3]);
    if (coefficient_free) {
        f2_sum(w, s[4], s[3], s[2]);
        f2_difference(w, s[5], s[1], s[0]);
        f2_sum(w, s[6], s[1], s[0]);
        f2_difference(w, s[7], s[3], s[2]);
    } else {
        f2_difference(w, s[4], s[1], s[0]);
        f2_difference(w, s[5], s[3], s[2]);
        f2_sum(w, s[6], s[3], s[2]);
        f2_sum(w, s[7], s[1], s[0]);
    }
}

static int f2_scheduled_direct(b4_f2_context *context) {
    f2_scheduled_state *state = context->scheduled;
    f2_arithmetic *w = &context->math;
    if (f2_guard_add(context, w->scratch[5]) ||
        f2_guard_add(context, w->scratch[6])) return 1;
    f2_sum(w, state->mapped[0], w->scratch[5], w->scratch[7]);
    f2_difference(w, state->mapped[1], w->scratch[5], w->scratch[7]);
    state->map_ready = 1;
    return 0;
}

static int f2_scheduled_double(b4_f2_context *context, unsigned extended,
                                unsigned direct) {
    f2_arithmetic *w = &context->math;
    f2_point *point = context->points + F2_SCHEDULE_RESULT;
    ++context->info.doubles;
    if (!direct) {
        f2_edwards_double(w, point, point, extended);
        return f2_guard_add(context, point->v[2]);
    }
    mpz_t *s = w->scratch;
    f2_multiply(w, s[0], point->v[0], point->v[0]);
    f2_multiply(w, s[1], point->v[1], point->v[1]);
    f2_multiply(w, s[2], point->v[2], point->v[2]);
    f2_scale(w, s[2], s[2], 2);
    f2_difference(w, s[6], s[1], s[0]);
    f2_sum(w, s[7], s[0], s[1]);
    mpz_neg(s[7], s[7]); f2_reduce(w, s[7]);
    f2_difference(w, s[5], s[6], s[2]);
    return f2_scheduled_direct(context);
}

static int f2_scheduled_add(b4_f2_context *context, unsigned table,
                             unsigned negative, unsigned extended,
                             unsigned direct, unsigned normalized,
                             unsigned coefficient_free) {
    f2_arithmetic *w = &context->math;
    f2_point *point = context->points + F2_SCHEDULE_RESULT;
    f2_scheduled_completed(w, point, context->points + table,
                             negative, normalized, coefficient_free);
    ++context->info.additions;
    if (direct) return f2_scheduled_direct(context);
    f2_finish_edwards(w, point, w->scratch[4], w->scratch[5],
                        w->scratch[6], w->scratch[7], extended);
    return f2_guard_add(context, point->v[2]);
}

int b4_f2_scheduled_begin(b4_f2_context *context, b4_f2_schedule *program,
                           b4_value n, b4_value d, const b4_value *point,
                           unsigned flags) {
    if (!context || !program || !point || context->info.status == 1 ||
        flags & ~1023u || ((flags & F2_S_DIRECT) && !(flags & F2_S_TRUSTED)) ||
        !canonical(n, 128) || !canonical(d, 128) ||
        b4_ready(context->math.arithmetic)) return -1;
    for (unsigned i = 0; i < 4; ++i)
        if (!canonical(point[i], 128)) return -1;
    if (!context->scheduled) {
        f2_scheduled_state *state = calloc(1, sizeof(*state));
        if (!state) return -2;
        mpz_inits(state->mapped[0], state->mapped[1], NULL);
        context->scheduled = state;
    }
    if (f2_points_reserve(context, 35)) return -2;
    b4_f2_abort(context);
    f2_scheduled_state *state = context->scheduled;
    state->program = program;
    atomic_fetch_add(&program->borrowers, 1);
    state->flags = flags; state->pc = 0; state->remaining = program->bits;
    state->table_count = (program->maximum + 1) / 2;
    state->table_index = 1; state->first = 1;
    state->run = state->addition = state->map_ready = 0;
    state->phase = state->table_count > 1 ? 0 : 2;
    memset(&context->info, 0, sizeof(context->info));
    context->info.status = 1; context->info.instructions = program->actions;
    context->info.work = 40 * program->actions + 32;
    context->guard_count = 0;
    atomic_store(&context->cancel, 0);
    mpz_set_ui(context->factor, 0);
    f2_arithmetic *w = &context->math;
    import_value(w->arithmetic->n, n); import_value(w->d, d);
    mpz_srcptr modulus = w->arithmetic->n;
    if (mpz_cmp_ui(modulus, 3) < 0 || !mpz_odd_p(modulus) ||
        mpz_cmp(w->d, modulus) >= 0) { context->info.status = 0; return -1; }
    mpz_set_si(w->a, -1);
    w->model = w->direct = 0;
    w->fast = !!(flags & F2_S_TRIPLING);
    for (unsigned i = 0; i < 4; ++i) {
        import_value(context->points[0].v[i], point[i]);
        if (mpz_cmp(context->points[0].v[i], modulus) >= 0) {
            context->info.status = 0; return -1;
        }
    }
    context->points[0].extended = 1;
    if (f2_membership(w, context->points)) { context->info.status = 0; return -1; }
    f2_point_copy(context->points + F2_SCHEDULE_BASE, context->points);
    mpz_fdiv_q_2exp(w->scratch[0], modulus, 1);
    if (mpz_cmp(w->d, w->scratch[0]) > 0) mpz_sub(w->d, w->d, modulus);
    for (unsigned i = 0; i < 35; ++i) context->points[i].cached_ready = 0;
    f2_point *result = context->points + F2_SCHEDULE_RESULT;
    mpz_set_ui(result->v[0], 0); mpz_set_ui(result->v[1], 1);
    mpz_set_ui(result->v[2], 1); mpz_set_ui(result->v[3], 0);
    result->extended = 1;
    context->info.work += 40 * state->table_count + 16;
    return f2_guard_add(context, context->points[0].v[2]);
}

static int f2_scheduled_finish(b4_f2_context *context) {
    f2_scheduled_state *state = context->scheduled;
    f2_point *result = context->points + F2_SCHEDULE_RESULT;
    f2_arithmetic *w = &context->math;
    if (!(state->flags & F2_S_TRUSTED)) {
        context->info.work += 16;
        unsigned nonzero = 0;
        for (unsigned i = 0; i < 4; ++i) nonzero |= !!mpz_sgn(result->v[i]);
        if (nonzero && f2_membership(w, result)) {
            context->info.status = 6; return 1;
        }
    }
    if (!state->map_ready) {
        f2_sum(w, state->mapped[0], result->v[2], result->v[1]);
        f2_difference(w, state->mapped[1], result->v[2], result->v[1]);
        state->map_ready = 1;
    }
    if (state->flags & F2_S_POOLED) {
        if (f2_guard_add(context, state->mapped[0]) ||
            f2_guard_add(context, state->mapped[1]) || f2_guard_flush(context)) return 1;
    } else {
        if (f2_guard_flush(context)) return 1;
        unsigned saturated = 0;
        context->info.work += 8;
        for (unsigned i = 0; i < 2; ++i) {
            if (f2_unit(context, state->mapped[i])) {
                if (context->info.status == 3) return 1;
                if (i == 1) saturated = 1;
            }
        }
        if (!(state->flags & F2_S_REUSE_CHART)) {
            if (f2_unit(context, state->mapped[1])) {
                if (context->info.status == 3) return 1;
                saturated = 1;
            }
        }
        if (saturated) { context->info.status = 4; return 1; }
    }
    context->info.status = 2;
    context->info.output_extended = result->extended;
    return 1;
}

static int f2_scheduled_action(b4_f2_context *context) {
    f2_scheduled_state *state = context->scheduled;
    b4_f2_schedule *program = state->program;
    f2_arithmetic *w = &context->math;
    f2_point *result = context->points + F2_SCHEDULE_RESULT;
    ++context->info.position;
    if (state->phase == 0) {
        f2_point *twice = context->points + F2_SCHEDULE_TWICE;
        f2_edwards_double(w, twice, context->points, 1);
        ++context->info.doubles;
        if (f2_guard_add(context, twice->v[2])) return 1;
        f2_scheduled_cache(w, twice, 0);
        state->phase = 1;
        return 0;
    }
    if (state->phase == 1) {
        unsigned i = state->table_index;
        f2_point *twice = context->points + F2_SCHEDULE_TWICE;
        if (!(state->flags & F2_S_READD)) f2_scheduled_cache(w, twice, 0);
        f2_scheduled_completed(w, context->points + i - 1, twice, 0, 0, 0);
        f2_finish_edwards(w, context->points + i, w->scratch[4], w->scratch[5],
                            w->scratch[6], w->scratch[7], 1);
        ++context->info.additions;
        if (f2_guard_add(context, context->points[i].v[2])) return 1;
        if (++state->table_index == state->table_count) state->phase = 2;
        return 0;
    }
    if (state->phase == 2) {
        if (state->flags & F2_S_NORMALIZED) {
            unsigned short slots[32];
            for (unsigned i = 0; i < state->table_count; ++i) slots[i] = i;
            if (f2_normalize(context, slots, state->table_count,
                               !!(state->flags & F2_S_INVERSE_FIRST))) return 1;
        }
        state->table_index = 0; state->phase = 3;
        return 0;
    }
    if (state->phase == 3) {
        f2_scheduled_cache(w, context->points + state->table_index,
                             !!(state->flags & F2_S_COEFFICIENT_FREE));
        context->info.work += 4;
        if (++state->table_index == state->table_count) {
            state->phase = 4;
            if (program->mixed && (state->flags & F2_S_SEED)) {
                /* The existing mixed path seeds its original projective
                 * input even when its fixed-addend table was normalized. */
                f2_point_copy(result, context->points + F2_SCHEDULE_BASE);
                state->pc = 1;
            }
        }
        return 0;
    }
    if (program->mixed) {
        if (state->pc == program->size) return f2_scheduled_finish(context);
        unsigned operation = program->code[state->pc++];
        unsigned final = state->pc == program->size;
        unsigned next = final ? 0 : program->code[state->pc];
        unsigned extended = final || next == 4 || next == 5 ||
                            (next == 3 && !(state->flags & F2_S_TRIPLING));
        if (operation == 2)
            return f2_scheduled_double(context, extended,
                        final && (state->flags & F2_S_DIRECT));
        if (operation == 3) {
            ++context->info.triples;
            if (state->flags & F2_S_TRIPLING) f2_edwards_triple(w, result, result, extended);
            else {
                f2_point *twice = &context->temporary;
                f2_edwards_double(w, twice, result, 1);
                if (f2_guard_add(context, twice->v[2])) return 1;
                f2_scheduled_cache(w, result, 0);
                f2_scheduled_completed(w, twice, result, 0, 0, 0);
                f2_finish_edwards(w, result, w->scratch[4], w->scratch[5],
                                    w->scratch[6], w->scratch[7], 1);
            }
            return f2_guard_add(context, result->v[2]);
        }
        return f2_scheduled_add(context, 0, operation == 5, extended,
                   final && (state->flags & F2_S_DIRECT),
                   !!(state->flags & F2_S_NORMALIZED),
                   !!(state->flags & F2_S_COEFFICIENT_FREE));
    }
    if (state->addition) {
        state->addition = 0;
        unsigned index = (unsigned)(abs(state->digit) - 1) / 2;
        return f2_scheduled_add(context, index, state->digit < 0,
                   !state->remaining, !state->remaining && (state->flags & F2_S_DIRECT),
                   !!(state->flags & F2_S_NORMALIZED),
                   !!(state->flags & F2_S_COEFFICIENT_FREE));
    }
    if (!state->run) {
        if (state->pc == program->size) return f2_scheduled_finish(context);
        if (program->sparse) {
            state->run = f2_u16(program->code + state->pc);
            state->digit = (int)program->code[state->pc + 2] - 64;
            state->pc += 3;
        } else {
            state->run = 1;
            state->digit = (int)program->code[state->pc++] - 64;
        }
        if (state->first && (state->flags & F2_S_SEED)) {
            f2_point_copy(result, context->points + (state->digit - 1) / 2);
            --state->remaining; state->run = 0; state->first = 0;
            return 0;
        }
        state->first = 0;
    }
    --state->run; --state->remaining;
    state->addition = !state->run && state->digit;
    return f2_scheduled_double(context,
               (!state->run && state->digit) || !state->remaining,
               !state->remaining && !state->digit && (state->flags & F2_S_DIRECT));
}

int b4_f2_scheduled_get(const b4_f2_context *context, unsigned field, b4_atom *out) {
    if (!f2_scheduled_active(context) || !out || field > 6) return -1;
    f2_scheduled_state *state = context->scheduled;
    if (field == 4) {
        if (context->info.status != 3) return -1;
        export_value(out->data, &out->size, context->factor);
    } else {
        if (context->info.status != 2) return -1;
        if (field < 4) {
            if (state->flags & F2_S_DIRECT) return -1;
            export_value(out->data, &out->size,
                         context->points[F2_SCHEDULE_RESULT].v[field]);
        } else export_value(out->data, &out->size, state->mapped[field - 5]);
    }
    return 0;
}
