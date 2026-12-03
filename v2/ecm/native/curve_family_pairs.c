/* Existing +/- and wheel continuation, with resident GMP tables and exact
 * two-prime recovery. Programs contain metadata only, never curve points. */
#define CURVE_FAMILY_PAIR_PRIMES 32768u
#define CURVE_FAMILY_PAIR_TABLE 65537u

typedef struct { mpz_t v[2]; } curve_family_pair_point;
typedef struct { uint64_t v[4]; } curve_family_pair_record;

struct ecm_curve_family_pair_program {
    uint64_t b1, b2, lo, hi, distance, wheel;
    curve_family_pair_record *records;
    size_t count;
    atomic_uint borrowers;
};

enum { FP_SETUP, FP_BABY, FP_TERMS, FP_TERM_REPLAY, FP_SCALAR_REPLAY };
enum { FP_IDLE, FP_STEP, FP_GIANT, FP_PREVIOUS, FP_DIRECT, FP_RECOVER };

struct curve_family_pairs_state {
    curve_family_pair_point base, step, giant, previous, last, older;
    curve_family_pair_point *baby;
    uint64_t *offsets;
    mpz_t *terms;
    curve_family_pair_record *certificates;
    mpz_t product, divisor;
    size_t baby_capacity, term_capacity, babies, count, recovery, position;
    uint64_t b1, b2, distance, wheel, center, next, baby_next;
    unsigned active, phase, operation, side, batch;
    ecm_curve_family_pair_program *program;
};

unsigned ecm_curve_family_pairs_abi(void) { return 1; }

static uint64_t curve_family_pair_word(const unsigned char *p) {
    uint64_t value = 0;
    for (unsigned i = 0; i < 8; ++i) value |= (uint64_t)p[i] << (8 * i);
    return value;
}

static uint64_t curve_family_pair_gcd(uint64_t a, uint64_t b) {
    while (b) { uint64_t next = a % b; a = b; b = next; }
    return a;
}

static int curve_family_pair_geometry(uint64_t b1, uint64_t b2,
                               uint64_t distance, uint64_t wheel) {
    if (b1 < 2 || b1 > b2 || b2 > UINT32_MAX || distance > 131072 ||
        wheel > 65536) return 0;
    if (wheel) return !(wheel & 1) && wheel >= 2 && distance == wheel / 2;
    return !distance || (distance >= 2 && !(distance & 1) &&
                         2 * distance < b1 - !(b1 & 1));
}

int ecm_curve_family_pair_program_destroy(ecm_curve_family_pair_program *program) {
    if (!program) return 0;
    if (atomic_load(&program->borrowers)) return -1;
    free(program->records); free(program);
    return 0;
}

/* Repeat the Python inverse-map proof independently. Primality is supplied
 * by the private sieve, just as for ecm_block_create's declared prime vector.
 * The 64-bit centers deliberately include values just beyond UINT32_MAX. */
int ecm_curve_family_pair_program_create(ecm_curve_family_pair_program **out,
                                 unsigned long long b1, unsigned long long b2,
                                 unsigned long long lo, unsigned long long hi,
                                 unsigned long long distance,
                                 unsigned long long wheel,
                                 const unsigned char *primes, size_t prime_size,
                                 const unsigned char *code, size_t code_size) {
    if (!out) return -1;
    *out = NULL;
    if (!curve_family_pair_geometry(b1, b2, distance, wheel) || lo <= b1 || lo >= hi ||
        hi > b2 + 1 || hi - lo > 65536 || prime_size % 8 || code_size % 32 ||
        prime_size / 8 > CURVE_FAMILY_PAIR_PRIMES || code_size / 32 > prime_size / 8 ||
        (prime_size && !primes) || (code_size && !code) ||
        (wheel && ((lo != b1 + 1 && lo % wheel != distance) ||
                   (hi != b2 + 1 && hi % wheel != distance)))) return -1;
    size_t count = prime_size / 8, records = code_size / 32;
    unsigned char *seen = count ? calloc(count, 1) : NULL;
    if (count && !seen) return -2;
    int result = -1;
    uint64_t prior = lo - 1;
    for (size_t i = 0; i < count; ++i) {
        uint64_t prime = curve_family_pair_word(primes + 8 * i);
        if (prime <= prior || prime < lo || prime >= hi || !(prime & 1)) goto done;
        prior = prime;
    }
    uint64_t prior_center = 0, prior_offset = 0;
    for (size_t i = 0; i < records; ++i) {
        uint64_t center = curve_family_pair_word(code + 32 * i);
        uint64_t offset = curve_family_pair_word(code + 32 * i + 8);
        if ((i && (center < prior_center ||
             (center == prior_center && offset <= prior_offset))) ||
            (!curve_family_pair_word(code + 32 * i + 16) &&
             !curve_family_pair_word(code + 32 * i + 24))) goto done;
        prior_center = center; prior_offset = offset;
        for (unsigned side = 0; side < 2; ++side) {
            uint64_t prime = curve_family_pair_word(code + 32 * i + 16 + 8 * side);
            if (!prime) continue;
            size_t left = 0, right = count;
            while (left < right) {
                size_t middle = left + (right - left) / 2;
                if (curve_family_pair_word(primes + 8 * middle) < prime) left = middle + 1;
                else right = middle;
            }
            if (left == count || seen[left] ||
                curve_family_pair_word(primes + 8 * left) != prime) goto done;
            uint64_t expected_center = prime, expected_offset = 0;
            unsigned expected_side = 0;
            if (distance && curve_family_pair_gcd(prime, 2 * distance) == 1) {
                uint64_t origin = wheel ? 0 : b1 - !(b1 & 1);
                uint64_t candidate = origin +
                    ((prime - origin + distance) / (2 * distance)) * (2 * distance);
                uint64_t delta = prime < candidate ? candidate - prime : prime - candidate;
                if (delta && !(wheel && !candidate)) {
                    expected_center = candidate; expected_offset = delta;
                    expected_side = prime > candidate;
                }
            }
            if (center != expected_center || offset != expected_offset ||
                side != expected_side) goto done;
            seen[left] = 1;
        }
    }
    for (size_t i = 0; i < count; ++i) if (!seen[i]) goto done;
    ecm_curve_family_pair_program *program = calloc(1, sizeof(*program));
    if (!program) { result = -2; goto done; }
    program->records = records ? malloc(records * sizeof(*program->records)) : NULL;
    if (records && !program->records) { free(program); result = -2; goto done; }
    program->b1 = b1; program->b2 = b2; program->lo = lo; program->hi = hi;
    program->distance = distance; program->wheel = wheel; program->count = records;
    atomic_init(&program->borrowers, 0);
    for (size_t i = 0; i < records; ++i)
        for (unsigned j = 0; j < 4; ++j)
            program->records[i].v[j] = curve_family_pair_word(code + 32 * i + 8 * j);
    *out = program; result = 0;
done:
    free(seen);
    return result;
}

static void curve_family_pair_init(curve_family_pair_point *point) {
    mpz_inits(point->v[0], point->v[1], NULL);
}

static void curve_family_pair_clear(curve_family_pair_point *point) {
    mpz_clears(point->v[0], point->v[1], NULL);
}

static int curve_family_pairs_active(const ecm_curve_family_context *context) {
    return context && context->pairs && context->pairs->active;
}

static void curve_family_pairs_release(curve_family_pairs_state *state) {
    if (state->program) atomic_fetch_sub(&state->program->borrowers, 1);
    state->program = NULL; state->position = 0;
}

static void curve_family_pairs_abort(ecm_curve_family_context *context) {
    curve_family_pairs_state *state = context->pairs;
    if (!state) return;
    curve_family_pairs_release(state);
    if (state->active) context->math.arithmetic->mode = 0;
    state->active = 0; state->operation = FP_IDLE;
}

static void curve_family_pairs_free(ecm_curve_family_context *context) {
    curve_family_pairs_state *state = context->pairs;
    if (!state) return;
    curve_family_pairs_abort(context);
    curve_family_pair_clear(&state->base); curve_family_pair_clear(&state->step);
    curve_family_pair_clear(&state->giant); curve_family_pair_clear(&state->previous);
    curve_family_pair_clear(&state->last); curve_family_pair_clear(&state->older);
    for (size_t i = 0; i < state->baby_capacity; ++i) curve_family_pair_clear(state->baby + i);
    for (size_t i = 0; i < state->term_capacity; ++i) mpz_clear(state->terms[i]);
    mpz_clears(state->product, state->divisor, NULL);
    free(state->baby); free(state->offsets); free(state->terms);
    free(state->certificates); free(state); context->pairs = NULL;
}

static int curve_family_pairs_reserve(ecm_curve_family_context *context, size_t babies, size_t terms) {
    if (!context->pairs) {
        curve_family_pairs_state *state = calloc(1, sizeof(*state));
        if (!state) return -2;
        curve_family_pair_init(&state->base); curve_family_pair_init(&state->step);
        curve_family_pair_init(&state->giant); curve_family_pair_init(&state->previous);
        curve_family_pair_init(&state->last); curve_family_pair_init(&state->older);
        mpz_inits(state->product, state->divisor, NULL);
        context->pairs = state;
    }
    curve_family_pairs_state *state = context->pairs;
    if (babies > state->baby_capacity) {
        curve_family_pair_point *points = calloc(babies, sizeof(*points));
        uint64_t *offsets = calloc(babies, sizeof(*offsets));
        if (!points || !offsets) { free(points); free(offsets); return -2; }
        for (size_t i = 0; i < babies; ++i) curve_family_pair_init(points + i);
        for (size_t i = 0; i < state->baby_capacity; ++i) curve_family_pair_clear(state->baby + i);
        free(state->baby); free(state->offsets);
        state->baby = points; state->offsets = offsets; state->baby_capacity = babies;
    }
    if (terms > state->term_capacity) {
        mpz_t *values = calloc(terms, sizeof(*values));
        curve_family_pair_record *records = calloc(terms, sizeof(*records));
        if (!values || !records) { free(values); free(records); return -2; }
        for (size_t i = 0; i < terms; ++i) mpz_init(values[i]);
        for (size_t i = 0; i < state->term_capacity; ++i) mpz_clear(state->terms[i]);
        free(state->terms); free(state->certificates);
        state->terms = values; state->certificates = records; state->term_capacity = terms;
    }
    return 0;
}

int ecm_curve_family_pairs_begin(ecm_curve_family_context *context, const ecm_value *fields,
                          unsigned long long b1, unsigned long long b2,
                          unsigned distance, unsigned wheel, unsigned batch) {
    if (!context || !fields || context->info.status == 1 ||
        ecm_ready(context->math.arithmetic) || !batch || batch > 65536 ||
        !curve_family_pair_geometry(b1, b2, distance, wheel)) return -1;
    for (unsigned i = 0; i < 4; ++i) if (!canonical(fields[i], 128)) return -1;
    size_t babies = distance ? distance / 2 + 1 : 0;
    if (babies > CURVE_FAMILY_PAIR_TABLE) return -1;
    if (curve_family_pairs_reserve(context, babies, batch)) return -2;
    ecm_curve_family_abort(context);
    curve_family_pairs_state *state = context->pairs;
    ecm_context *c = context->math.arithmetic;
    import_value(c->n, fields[0]); import_value(state->base.v[0], fields[1]);
    import_value(state->base.v[1], fields[2]); import_value(c->a24, fields[3]);
    c->modulus_size = c->a24_size = 0; c->curve_family_cubic = 0;
    if (mpz_cmp_ui(c->n, 3) < 0 || mpz_even_p(c->n) ||
        mpz_cmp(state->base.v[0], c->n) >= 0 ||
        mpz_cmp(state->base.v[1], c->n) >= 0 || mpz_cmp(c->a24, c->n) >= 0)
        return -1;
    memset(&context->info, 0, sizeof(context->info));
    atomic_store(&context->cancel, 0); mpz_set_ui(context->factor, 0);
    /* Producer already checked the chart. Repeat units/discriminant, charge
     * refusal, and never manufacture a Suyama point or replay stage one. */
    for (unsigned i = 0; i < 2; ++i) {
        ++context->info.work; mpz_gcd(state->divisor, state->base.v[i], c->n);
        if (mpz_cmp_ui(state->divisor, 1)) return -1;
    }
    mpz_mul_ui(c->scratch[0], c->a24, 4); mpz_sub_ui(c->scratch[0], c->scratch[0], 2);
    mpz_mul(c->scratch[0], c->scratch[0], c->scratch[0]);
    mpz_sub_ui(c->scratch[0], c->scratch[0], 4);
    ++context->info.work; mpz_gcd(state->divisor, c->scratch[0], c->n);
    if (mpz_cmp_ui(state->divisor, 1)) return -1;
    state->active = 1; state->phase = FP_SETUP; state->operation = FP_IDLE;
    state->b1 = b1; state->b2 = b2; state->distance = distance; state->wheel = wheel;
    state->batch = batch; state->next = b1 + 1; state->count = state->recovery = 0;
    state->babies = state->side = 0; mpz_set_ui(state->product, 1);
    context->info.status = 1;
    return 0;
}

int ecm_curve_family_pairs_feed(ecm_curve_family_context *context, ecm_curve_family_pair_program *program) {
    if (!curve_family_pairs_active(context) || context->info.status != 9 || !program) return -1;
    curve_family_pairs_state *state = context->pairs;
    if (state->program || program->b1 != state->b1 || program->b2 != state->b2 ||
        program->distance != state->distance || program->wheel != state->wheel ||
        program->lo != state->next) return -1;
    state->program = program; state->position = 0;
    atomic_fetch_add(&program->borrowers, 1); context->info.status = 1;
    return 0;
}

static void curve_family_pairs_scalar(ecm_curve_family_context *context, uint64_t scalar, unsigned operation) {
    curve_family_pairs_state *state = context->pairs;
    context->info.work += bits64(scalar) + 1;
    math_ui(context->math.arithmetic, state->base.v, scalar);
    state->operation = operation;
}

static int curve_family_pairs_proper(ecm_curve_family_context *context) {
    curve_family_pairs_state *state = context->pairs;
    if (mpz_cmp_ui(state->divisor, 1) <= 0 ||
        mpz_cmp(state->divisor, context->math.arithmetic->n) >= 0) return 0;
    mpz_set(context->factor, state->divisor); context->info.status = 3;
    return 1;
}

static void curve_family_pairs_append(ecm_curve_family_context *context, mpz_srcptr value) {
    curve_family_pairs_state *state = context->pairs;
    mpz_set(state->terms[state->count], value);
    state->certificates[state->count++] = state->program->records[state->position++];
    modular_product(context->math.arithmetic, state->product, state->product, value);
    ++context->info.work;
}

static void curve_family_pairs_side(curve_family_pairs_state *state) {
    if (!state->side) state->side = 1;
    else { state->phase = FP_TERM_REPLAY; ++state->recovery; }
}

static int curve_family_pairs_scalar_action(ecm_curve_family_context *context) {
    curve_family_pairs_state *state = context->pairs;
    ecm_context *c = context->math.arithmetic;
    if (!c->done && c->bit >= 0) {
        if (mpz_tstbit(c->scalar, (mp_bitcnt_t)c->bit)) ladder_bit(c, 2, 1);
        else ladder_bit(c, 1, 2);
        --c->bit;
        return 0;
    }
    c->mode = 0;
    unsigned operation = state->operation;
    state->operation = FP_IDLE;
    if (operation == FP_STEP) {
        save_pair(c, state->step.v, 1);
        curve_family_pairs_scalar(context, state->center, FP_GIANT);
    } else if (operation == FP_GIANT) {
        save_pair(c, state->giant.v, 1);
        curve_family_pairs_scalar(context, state->center - 2 * state->distance, FP_PREVIOUS);
    } else if (operation == FP_PREVIOUS) {
        save_pair(c, state->previous.v, 1); state->phase = FP_TERMS;
    } else if (operation == FP_DIRECT) {
        curve_family_pairs_append(context, c->z[1]);
    } else if (operation == FP_RECOVER) {
        ++context->info.work; mpz_gcd(state->divisor, c->z[1], c->n);
        if (curve_family_pairs_proper(context)) return 1;
        curve_family_pairs_side(state);
    } else { context->info.status = 6; return 1; }
    return 0;
}

static int curve_family_pairs_check(ecm_curve_family_context *context) {
    curve_family_pairs_state *state = context->pairs;
    ecm_context *c = context->math.arithmetic;
    if (state->phase == FP_SCALAR_REPLAY) {
        uint64_t prime = state->certificates[state->recovery].v[2 + state->side];
        if (prime) curve_family_pairs_scalar(context, prime, FP_RECOVER);
        else { ++context->info.work; curve_family_pairs_side(state); }
        return 0;
    }
    if (state->phase == FP_TERM_REPLAY && state->recovery == state->count) {
        context->info.status = 2; return 1;
    }
    ++context->info.work;
    mpz_gcd(state->divisor, state->phase == FP_TERM_REPLAY ?
               state->terms[state->recovery] : state->product, c->n);
    if (curve_family_pairs_proper(context)) return 1;
    if (!mpz_cmp(state->divisor, c->n)) {
        if (state->phase == FP_TERM_REPLAY) {
            state->phase = FP_SCALAR_REPLAY; state->side = 0;
        } else { state->phase = FP_TERM_REPLAY; state->recovery = 0; }
    } else if (state->phase == FP_TERM_REPLAY) ++state->recovery;
    else { state->count = 0; mpz_set_ui(state->product, 1); }
    return 0;
}

static int curve_family_pairs_action(ecm_curve_family_context *context) {
    curve_family_pairs_state *state = context->pairs;
    ecm_context *c = context->math.arithmetic;
    ++context->info.position;
    if (state->operation) return curve_family_pairs_scalar_action(context);
    if (state->phase == FP_SETUP) {
        state->center = state->wheel ?
            ((state->b1 + 1 + state->distance) / state->wheel) * state->wheel :
            state->b1 - !(state->b1 & 1);
        if (state->wheel && state->center < state->wheel) state->center = state->wheel;
        ++context->info.work;
        if (state->distance) {
            load_pair(c, 0, state->base.v); doubling(c, 1, 0);
            ++context->info.doubles; ++context->info.work;
            if (state->wheel) {
                save_pair(c, state->step.v, 1);
                pair_set(state->baby[0].v, state->base.v); state->offsets[0] = 1;
                pair_set(state->last.v, state->base.v); pair_set(state->older.v, state->base.v);
                state->babies = 1; state->baby_next = 3;
            } else {
                save_pair(c, state->baby[1].v, 1); state->offsets[1] = 2;
                state->babies = 2; state->baby_next = 4;
            }
            state->phase = FP_BABY;
        } else state->phase = FP_TERMS;
        return 0;
    }
    if (state->phase == FP_BABY) {
        if (state->baby_next > state->distance) {
            if (state->wheel) curve_family_pairs_scalar(context, state->wheel, FP_STEP);
            else {
                load_pair(c, 0, state->baby[state->babies - 1].v); doubling(c, 1, 0);
                save_pair(c, state->step.v, 1); ++context->info.doubles;
                context->info.work += 2;
                curve_family_pairs_scalar(context, state->center, FP_GIANT);
            }
            return 0;
        }
        context->info.work += 2;
        if (state->wheel) {
            load_pair(c, 0, state->last.v); load_pair(c, 1, state->step.v);
            load_pair(c, 2, state->older.v); addition(c, 3, 0, 1, 2);
            pair_set(state->older.v, state->last.v); save_pair(c, state->last.v, 3);
            if (curve_family_pair_gcd(state->baby_next, state->wheel) == 1) {
                pair_set(state->baby[state->babies].v, state->last.v);
                state->offsets[state->babies++] = state->baby_next;
            }
            ++context->info.additions;
        } else {
            load_pair(c, 0, state->baby[state->babies - 1].v);
            if (state->babies == 2) { doubling(c, 3, 0); ++context->info.doubles; }
            else {
                load_pair(c, 1, state->baby[1].v);
                load_pair(c, 2, state->baby[state->babies - 2].v);
                addition(c, 3, 0, 1, 2); ++context->info.additions;
            }
            save_pair(c, state->baby[state->babies].v, 3);
            state->offsets[state->babies++] = state->baby_next;
        }
        state->baby_next += 2;
        return 0;
    }
    if (state->phase == FP_TERM_REPLAY || state->phase == FP_SCALAR_REPLAY ||
        state->count == state->batch) return curve_family_pairs_check(context);
    if (state->program && state->position == state->program->count) {
        state->next = state->program->hi;
        curve_family_pairs_release(state);
    }
    if (!state->program) {
        if (state->next == state->b2 + 1) {
            if (state->count) return curve_family_pairs_check(context);
            context->info.status = 2; return 1;
        }
        context->info.status = 9; return 1; /* Funded metadata refill only. */
    }
    const curve_family_pair_record *record = state->program->records + state->position;
    uint64_t center = record->v[0], offset = record->v[1];
    if (!offset) { curve_family_pairs_scalar(context, center, FP_DIRECT); return 0; }
    if (state->center < center) {
        context->info.work += 2; load_pair(c, 0, state->giant.v);
        if (state->wheel && state->center == state->wheel) {
            doubling(c, 3, 0); ++context->info.doubles;
        } else {
            load_pair(c, 1, state->step.v); load_pair(c, 2, state->previous.v);
            addition(c, 3, 0, 1, 2); ++context->info.additions;
        }
        pair_set(state->previous.v, state->giant.v); save_pair(c, state->giant.v, 3);
        state->center += 2 * state->distance;
        return 0;
    }
    size_t left = state->wheel ? 0 : 1, right = state->babies;
    while (left < right) {
        size_t middle = left + (right - left) / 2;
        if (state->offsets[middle] < offset) left = middle + 1;
        else right = middle;
    }
    if (state->center != center || left == state->babies || state->offsets[left] != offset) {
        context->info.status = 6; return 1;
    }
    /* One term is one cooperative action; same-center points remain resident.
     * Copy certificates before a program can be released or evicted. */
    mpz_t *s = context->math.scratch;
    modular_product(c, s[0], state->giant.v[0], state->baby[left].v[1]);
    modular_product(c, s[1], state->baby[left].v[0], state->giant.v[1]);
    mpz_sub(s[0], s[0], s[1]); mpz_mod(s[0], s[0], c->n);
    ++context->info.work; curve_family_pairs_append(context, s[0]);
    return 0;
}

unsigned long long ecm_curve_family_pairs_stat(const ecm_curve_family_context *context, unsigned field) {
    if (!context || !context->pairs) return 0;
    const curve_family_pairs_state *s = context->pairs;
    switch (field) {
    case 0: return s->phase;
    case 1: return s->next;
    case 2: return s->center;
    case 3: return s->babies;
    case 4: return s->count;
    case 5: return s->recovery;
    case 6: return s->side;
    case 7: return s->position;
    case 8: return s->operation;
    default: return 0;
    }
}

/* Optional terminal diagnostic exports; production exports only the factor.
 * No point/table crosses the boundary during execution or metadata refill. */
int ecm_curve_family_pairs_get(const ecm_curve_family_context *context, unsigned field, size_t index,
                       ecm_atom *out) {
    if (!context || !context->pairs || !out || context->info.status == 1 ||
        context->info.status == 9) return -1;
    const curve_family_pairs_state *s = context->pairs;
    mpz_srcptr value = NULL;
    if (!field && context->info.status == 3) value = context->factor;
    else if (field >= 1 && field <= 2) value = s->base.v[field - 1];
    else if (field >= 3 && field <= 4) value = s->step.v[field - 3];
    else if (field >= 5 && field <= 6) value = s->giant.v[field - 5];
    else if (field >= 7 && field <= 8) value = s->previous.v[field - 7];
    else if (field == 9) value = s->product;
    else if (field == 10 && index < s->count) value = s->terms[index];
    else if (field >= 11 && field <= 12 && index < s->babies)
        value = s->baby[index].v[field - 11];
    if (!value) return -1;
    export_value(out->data, &out->size, value);
    return 0;
}
