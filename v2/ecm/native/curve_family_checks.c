/* Small bounded search-boundary arithmetic; no formula or field FFI loop. */
#define CURVE_FAMILY_HISTORY 1024

typedef struct {
    mpz_t coefficient, x, z;
} curve_family_seen_point;

struct curve_family_checks_state {
    mpz_t modulus, x, z, coefficient, result, divisor;
    curve_family_seen_point *history;
    unsigned count, ready;
};

unsigned ecm_curve_family_checks_abi(void) { return 2; }

static void curve_family_checks_free(ecm_curve_family_context *context) {
    curve_family_checks_state *state = context->checks;
    if (!state) return;
    for (unsigned i = 0; i < state->count; ++i)
        mpz_clears(state->history[i].coefficient, state->history[i].x,
                     state->history[i].z, NULL);
    free(state->history);
    mpz_clears(state->modulus, state->x, state->z, state->coefficient,
                 state->result, state->divisor, NULL);
    free(state); context->checks = NULL;
}

/* Results: 0 ready, 1 proper factor, 2 saturated, 3 low order,
 * 4 duplicate, 5 singular handoff. Negative results refuse the import.
 * Operations: 0 chart, 1 Edwards (Y,Z) map, 2 handoff, 3 inverse,
 * 4 duplicate-and-insert, 5 trusted light handoff. All input fields are
 * canonical n,X,Z,coefficient. The light handoff's producer proved nonsingularity.
 */
int ecm_curve_family_checks_run(ecm_curve_family_context *context, const ecm_value *fields,
                        unsigned operation, unsigned long long *incurred) {
    if (!incurred) return -1;
    *incurred = 0;
    if (!context || !fields || operation > 5 || context->info.status == 1) return -1;
    for (unsigned i = 0; i < 4; ++i) if (!canonical(fields[i], 128)) return -1;
    if (!context->checks) {
        curve_family_checks_state *state = calloc(1, sizeof(*state));
        if (!state) return -2;
        mpz_inits(state->modulus, state->x, state->z, state->coefficient,
                     state->result, state->divisor, NULL);
        context->checks = state;
    }
    curve_family_checks_state *state = context->checks;
    state->ready = 0;
    mpz_t *s = context->math.scratch;
    import_value(s[0], fields[0]);
    if (mpz_cmp_ui(s[0], 3) < 0 || mpz_even_p(s[0])) return -1;
    if (state->count && mpz_cmp(state->modulus, s[0])) return -1;
    mpz_set(state->modulus, s[0]);
    import_value(state->x, fields[1]); import_value(state->z, fields[2]);
    import_value(state->coefficient, fields[3]);
    if (mpz_cmp(state->x, s[0]) >= 0 || mpz_cmp(state->z, s[0]) >= 0 ||
        mpz_cmp(state->coefficient, s[0]) >= 0) return -1;
    state->ready = 1;
    if (operation == 4) {
        for (unsigned i = 0; i < state->count; ++i) {
            ++*incurred;
            curve_family_seen_point *prior = state->history + i;
            if (mpz_cmp(prior->coefficient, state->coefficient)) continue;
            mpz_mul(s[1], state->x, prior->z); mpz_mul(s[2], prior->x, state->z);
            mpz_sub(s[1], s[1], s[2]); mpz_mod(s[1], s[1], state->modulus);
            if (!mpz_sgn(s[1])) return 4;
        }
        if (state->count == CURVE_FAMILY_HISTORY) return -3;
        if (!state->history) {
            state->history = calloc(CURVE_FAMILY_HISTORY, sizeof(*state->history));
            if (!state->history) return -2;
        }
        curve_family_seen_point *entry = state->history + state->count++;
        mpz_init_set(entry->coefficient, state->coefficient);
        mpz_init_set(entry->x, state->x); mpz_init_set(entry->z, state->z);
        ++*incurred;
        return 0;
    }
    if (operation == 3) {
        *incurred += mpz_sizeinbase(state->modulus, 2) + 1;
        if (mpz_invert(state->result, state->x, state->modulus)) return 0;
        ++*incurred; mpz_gcd(state->divisor, state->x, state->modulus);
        return mpz_cmp(state->divisor, state->modulus) ? 1 : 2;
    }
    if (operation == 1) {
        mpz_add(s[1], state->z, state->x); mpz_sub(s[2], state->z, state->x);
        mpz_mod(state->x, s[1], state->modulus);
        mpz_mod(state->z, s[2], state->modulus);
    }
    for (unsigned i = 0; i < 2; ++i) {
        mpz_srcptr coordinate = (operation == 2 || operation == 5)
            ? (i ? state->x : state->z) : (i ? state->z : state->x);
        ++*incurred; mpz_gcd(state->divisor, coordinate, state->modulus);
        if (mpz_cmp_ui(state->divisor, 1) && mpz_cmp(state->divisor, state->modulus))
            return 1;
    }
    if (operation != 2 && operation != 5)
        return mpz_cmp_ui(state->divisor, 1) ? 2 : 0;
    if (!mpz_sgn(state->z)) return 2;
    if (operation == 5) return mpz_sgn(state->x) ? 0 : 3;
    for (unsigned i = 0; i < 2; ++i) {
        mpz_mul_ui(s[1], state->coefficient, 4);
        if (i) mpz_sub_ui(s[1], s[1], 4);
        ++*incurred; mpz_gcd(state->divisor, s[1], state->modulus);
        if (mpz_cmp_ui(state->divisor, 1))
            return mpz_cmp(state->divisor, state->modulus) ? 1 : 5;
    }
    return mpz_sgn(state->x) ? 0 : 3;
}

int ecm_curve_family_checks_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out) {
    if (!context || !context->checks || !context->checks->ready || !out || field > 3)
        return -1;
    const curve_family_checks_state *state = context->checks;
    mpz_srcptr value = field == 0 ? state->x : field == 1 ? state->z :
                         field == 2 ? state->divisor : state->result;
    export_value(out->data, &out->size, value);
    return 0;
}
