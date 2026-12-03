/* Feature-specific curve-package full-point arithmetic over ordinary GMP.
 * Included by packet.c only for the explicit curve-package build. No
 * Python APIs or global scratch. */

#define CURVE_FAMILY_MAX_NODES 2048u
#define CURVE_FAMILY_GUARDS 256u
#define CURVE_FAMILY_FAST 1u
#define CURVE_FAMILY_COEFFICIENT_FREE 2u
#define CURVE_FAMILY_CACHED 4u
#define CURVE_FAMILY_POOLED 8u
#define CURVE_FAMILY_AFFINE 16u
#define CURVE_FAMILY_NORMALIZE 32u
#define CURVE_FAMILY_FINAL 64u

struct ecm_curve_family_program {
    mpz_t scalar;
    unsigned char *code;
    size_t size, normalize_at, normalize_count;
    unsigned short *normalize;
    unsigned slots, output, model, native_tripling;
    atomic_uint borrowers;
};

static unsigned curve_family_u16(const unsigned char *p) {
    return (unsigned)p[0] | ((unsigned)p[1] << 8);
}

unsigned ecm_curve_family_abi(void) { return 1; }

int ecm_curve_family_program_create(ecm_curve_family_program **out, ecm_value scalar,
                          const unsigned char *code, size_t size,
                          unsigned slots, unsigned output, unsigned model,
                          unsigned native_tripling, size_t normalize_at,
                          const unsigned short *normalize, size_t count) {
    if (!out) return -1;
    *out = NULL;
    if (!canonical(scalar, 64) || size % 8 || size > CURVE_FAMILY_MAX_NODES * 8 ||
        (size && !code) || !slots || slots > CURVE_FAMILY_MAX_NODES + 1 ||
        output >= slots || model > 1 || native_tripling > 1 ||
        normalize_at > size / 8 || count > 64 || (count && !normalize))
        return -1;
    ecm_curve_family_program *program = calloc(1, sizeof(*program));
    if (!program) return -2;
    mpz_init(program->scalar);
    import_value(program->scalar, scalar);
    if (mpz_sgn(program->scalar) <= 0 || mpz_sizeinbase(program->scalar, 2) > 512) {
        mpz_clear(program->scalar); free(program); return -1;
    }
    mpz_t *values = calloc(slots, sizeof(*values));
    unsigned char *known = calloc(slots, 1), *extended = calloc(slots, 1);
    program->code = size ? malloc(size) : NULL;
    program->normalize = count ? malloc(count * sizeof(*normalize)) : NULL;
    if (!values || !known || !extended || (size && !program->code) ||
        (count && !program->normalize)) {
        free(values); free(known); free(extended);
        free(program->code); free(program->normalize);
        mpz_clear(program->scalar); free(program); return -2;
    }
    for (unsigned i = 0; i < slots; ++i) mpz_init(values[i]);
    mpz_t next, bound;
    mpz_inits(next, bound, NULL);
    mpz_mul_2exp(bound, program->scalar, 1); mpz_add_ui(bound, bound, 2);
    mpz_set_ui(values[0], 1); known[0] = extended[0] = 1;
    int status = 0;
    for (size_t i = 0; i < count; ++i) {
        if (normalize[i] >= slots) status = -1;
        for (size_t j = 0; j < i; ++j)
            if (normalize[i] == normalize[j]) status = -1;
    }
    for (size_t pc = 0; !status && pc <= size / 8; ++pc) {
        if (pc == normalize_at) {
            for (size_t i = 0; i < count; ++i)
                if (!known[normalize[i]]) status = -1;
        }
        if (pc == size / 8 || status) break;
        const unsigned char *p = code + 8 * pc;
        unsigned dest = curve_family_u16(p), left = curve_family_u16(p + 2);
        unsigned right = curve_family_u16(p + 4), op = p[6], flags = p[7];
        if (dest >= slots || left >= slots || right >= slots || flags > 1 ||
            !known[left] || !known[right]) { status = -1; break; }
        if (op == 2 || op == 3) {
            if (left != right || (op == 3 && !model && !native_tripling &&
                                  !extended[left])) { status = -1; break; }
            mpz_mul_ui(next, values[left], op);
        } else if (op == 4 || op == 5) {
            if (!model && (!extended[left] || !extended[right])) {
                status = -1; break;
            }
            if (op == 4) mpz_add(next, values[left], values[right]);
            else mpz_sub(next, values[left], values[right]);
        } else { status = -1; break; }
        if (mpz_sgn(next) <= 0 || mpz_cmp(next, bound) > 0) {
            status = -1; break;
        }
        mpz_set(values[dest], next);
        known[dest] = 1; extended[dest] = flags;
    }
    if (!status && (!known[output] || mpz_cmp(values[output], program->scalar) ||
                    (!model && !extended[output]))) status = -1;
    for (unsigned i = 0; i < slots; ++i) mpz_clear(values[i]);
    free(values); free(known); free(extended);
    mpz_clears(next, bound, NULL);
    if (status) {
        free(program->code); free(program->normalize);
        mpz_clear(program->scalar); free(program); return status;
    }
    if (size) memcpy(program->code, code, size);
    if (count) memcpy(program->normalize, normalize, count * sizeof(*normalize));
    program->size = size; program->normalize_at = normalize_at;
    program->normalize_count = count; program->slots = slots;
    program->output = output; program->model = model;
    program->native_tripling = native_tripling;
    atomic_init(&program->borrowers, 0);
    *out = program;
    return 0;
}

int ecm_curve_family_program_destroy(ecm_curve_family_program *program) {
    if (!program) return 0;
    if (atomic_load(&program->borrowers)) return -1;
    mpz_clear(program->scalar);
    free(program->code); free(program->normalize); free(program);
    return 0;
}

typedef struct {
    mpz_t v[4], cached[4];
    unsigned extended, cached_ready;
} curve_family_point;

typedef struct {
    ecm_context *arithmetic;
    mpz_t a, d, inverse_d, scratch[24];
    mpz_t inverse_modulus, inverse_parameter, proved_inverse;
    unsigned inverse_ready;
    unsigned model, fast, coefficient_free, cached_addends, direct;
} curve_family_arithmetic;

static void curve_family_multiply(curve_family_arithmetic *w, mpz_ptr out,
                         mpz_srcptr a, mpz_srcptr b) {
    modular_product(w->arithmetic, out, a, b);
}

static void curve_family_reduce(curve_family_arithmetic *w, mpz_ptr out) {
    mpz_mod(out, out, w->arithmetic->n);
}

static void curve_family_sum(curve_family_arithmetic *w, mpz_ptr out,
                    mpz_srcptr a, mpz_srcptr b) {
    mpz_add(out, a, b);
    curve_family_reduce(w, out);
}

static void curve_family_difference(curve_family_arithmetic *w, mpz_ptr out,
                           mpz_srcptr a, mpz_srcptr b) {
    mpz_sub(out, a, b);
    curve_family_reduce(w, out);
}

static void curve_family_scale(curve_family_arithmetic *w, mpz_ptr out,
                       mpz_srcptr value, unsigned constant) {
    mpz_mul_ui(out, value, constant);
    curve_family_reduce(w, out);
}

static void curve_family_point_copy(curve_family_point *out, const curve_family_point *in) {
    for (unsigned i = 0; i < 4; ++i) mpz_set(out->v[i], in->v[i]);
    out->extended = in->extended;
    out->cached_ready = 0;
}

static void curve_family_point_commit(curve_family_point *out, mpz_t *values, unsigned extended) {
    for (unsigned i = 0; i < 3; ++i) mpz_set(out->v[i], values[i]);
    if (extended) mpz_set(out->v[3], values[3]);
    else mpz_set_ui(out->v[3], 0);
    out->extended = extended;
    out->cached_ready = 0;
}

/* Output temporaries 20..23 avoid aliasing a last-use input register. */
static void curve_family_finish_edwards(curve_family_arithmetic *w, curve_family_point *out,
                               mpz_srcptr e, mpz_srcptr f,
                               mpz_srcptr g, mpz_srcptr h,
                               unsigned extended) {
    mpz_t *s = w->scratch;
    if (w->direct) {
        /* The controller guards E,F,G,H before discarding X,T and G. */
        curve_family_sum(w, s[20], f, h);
        curve_family_difference(w, s[21], f, h);
        mpz_set_ui(s[22], 1);
        curve_family_point_commit(out, s + 20, 0);
        return;
    }
    curve_family_multiply(w, s[20], e, f);
    curve_family_multiply(w, s[21], g, h);
    curve_family_multiply(w, s[22], f, g);
    if (extended) curve_family_multiply(w, s[23], e, h);
    curve_family_point_commit(out, s + 20, extended);
}

static void curve_family_edwards_add(curve_family_arithmetic *w, curve_family_point *out,
                            const curve_family_point *left, curve_family_point *right,
                            unsigned negative, unsigned extended) {
    mpz_t *s = w->scratch;
    mpz_srcptr x = left->v[0], y = left->v[1], z = left->v[2];
    mpz_srcptr t = left->v[3], u = right->v[0], v = right->v[1];
    mpz_srcptr scale = right->v[2], q = right->v[3];
    if (!right->cached_ready || !w->cached_addends) {
        curve_family_sum(w, right->cached[0], u, v);
        curve_family_difference(w, right->cached[1], v, u);
        if (!w->coefficient_free)
            curve_family_multiply(w, right->cached[2], w->d, q);
        right->cached_ready = 1;
    }
    curve_family_multiply(w, s[0], x, u); /* XX */
    if (negative) { mpz_neg(s[0], s[0]); curve_family_reduce(w, s[0]); }
    curve_family_multiply(w, s[1], y, v); /* YY */
    mpz_srcptr addend_sum = right->cached[negative ? 1 : 0];
    if (w->coefficient_free) {
        /* EFD HWCD-2: general a, including its exceptional-law contract. */
        curve_family_multiply(w, s[2], z, q);
        if (negative) { mpz_neg(s[2], s[2]); curve_family_reduce(w, s[2]); }
        if (mpz_cmp_ui(scale, 1)) curve_family_multiply(w, s[3], t, scale);
        else mpz_set(s[3], t);
        curve_family_sum(w, s[4], s[3], s[2]); /* E */
        curve_family_difference(w, s[8], x, y);
        curve_family_multiply(w, s[5], s[8], addend_sum);
        curve_family_sum(w, s[5], s[5], s[1]);
        curve_family_difference(w, s[5], s[5], s[0]); /* F */
        curve_family_multiply(w, s[8], w->a, s[0]);
        curve_family_sum(w, s[6], s[1], s[8]); /* G */
        curve_family_difference(w, s[7], s[3], s[2]); /* H */
    } else {
        curve_family_multiply(w, s[2], t, right->cached[2]);
        if (negative) { mpz_neg(s[2], s[2]); curve_family_reduce(w, s[2]); }
        if (mpz_cmp_ui(scale, 1)) curve_family_multiply(w, s[3], z, scale);
        else mpz_set(s[3], z);
        curve_family_sum(w, s[8], x, y);
        curve_family_multiply(w, s[4], s[8], addend_sum);
        curve_family_difference(w, s[4], s[4], s[0]);
        curve_family_difference(w, s[4], s[4], s[1]); /* E */
        curve_family_difference(w, s[5], s[3], s[2]); /* F */
        curve_family_sum(w, s[6], s[3], s[2]); /* G */
        curve_family_multiply(w, s[8], w->a, s[0]);
        curve_family_difference(w, s[7], s[1], s[8]); /* H */
    }
    curve_family_finish_edwards(w, out, s[4], s[5], s[6], s[7], extended);
}

static void curve_family_edwards_double(curve_family_arithmetic *w, curve_family_point *out,
                               const curve_family_point *point, unsigned extended) {
    mpz_t *s = w->scratch;
    mpz_srcptr x = point->v[0], y = point->v[1], z = point->v[2];
    curve_family_multiply(w, s[0], x, x);
    curve_family_multiply(w, s[1], y, y);
    curve_family_multiply(w, s[2], z, z);
    curve_family_scale(w, s[2], s[2], 2);
    curve_family_multiply(w, s[3], w->a, s[0]);
    curve_family_sum(w, s[4], x, y);
    curve_family_multiply(w, s[4], s[4], s[4]);
    curve_family_difference(w, s[4], s[4], s[0]);
    curve_family_difference(w, s[4], s[4], s[1]);
    curve_family_sum(w, s[6], s[3], s[1]);
    curve_family_difference(w, s[5], s[6], s[2]);
    curve_family_difference(w, s[7], s[3], s[1]);
    curve_family_finish_edwards(w, out, s[4], s[5], s[6], s[7], extended);
}

static void curve_family_edwards_triple(curve_family_arithmetic *w, curve_family_point *out,
                               const curve_family_point *point, unsigned extended) {
    mpz_t *s = w->scratch;
    mpz_srcptr x = point->v[0], y = point->v[1], z = point->v[2];
    curve_family_multiply(w, s[0], y, y); /* YY */
    curve_family_multiply(w, s[1], x, x);
    curve_family_multiply(w, s[1], s[1], w->a); /* aXX */
    curve_family_sum(w, s[2], s[0], s[1]); /* Ap */
    curve_family_multiply(w, s[3], z, z);
    curve_family_scale(w, s[3], s[3], 2);
    curve_family_difference(w, s[3], s[3], s[2]);
    curve_family_scale(w, s[3], s[3], 2); /* B */
    curve_family_multiply(w, s[4], s[1], s[3]); /* xB */
    curve_family_multiply(w, s[5], s[0], s[3]); /* yB */
    curve_family_difference(w, s[6], s[0], s[1]);
    curve_family_multiply(w, s[6], s[2], s[6]); /* AA */
    curve_family_difference(w, s[7], s[6], s[5]); /* F */
    curve_family_sum(w, s[8], s[6], s[4]); /* G */
    curve_family_sum(w, s[9], s[5], s[6]);
    curve_family_multiply(w, s[9], x, s[9]); /* xE */
    curve_family_difference(w, s[10], s[4], s[6]);
    curve_family_multiply(w, s[10], y, s[10]); /* yH */
    curve_family_multiply(w, s[11], z, s[7]); /* zF */
    if (w->direct) {
        /* Native tripling maps (zF ± yH); its four factors survive in
         * 9..12 until the controller has accumulated every guard. */
        curve_family_multiply(w, s[12], z, s[8]);
        curve_family_sum(w, s[20], s[11], s[10]);
        curve_family_difference(w, s[21], s[11], s[10]);
        mpz_set_ui(s[22], 1);
        curve_family_point_commit(out, s + 20, 0);
        return;
    }
    if (extended) {
        curve_family_multiply(w, s[12], z, s[8]);
        curve_family_multiply(w, s[20], s[9], s[11]);
        curve_family_multiply(w, s[21], s[10], s[12]);
        curve_family_multiply(w, s[22], s[11], s[12]);
        curve_family_multiply(w, s[23], s[9], s[10]);
    } else {
        /* Cancel only the checked input Z; no unknown-field assumption. */
        curve_family_multiply(w, s[20], s[9], s[7]);
        curve_family_multiply(w, s[21], s[10], s[8]);
        curve_family_multiply(w, s[22], s[11], s[8]);
    }
    curve_family_point_commit(out, s + 20, extended);
}

static int curve_family_hessian_identity(curve_family_arithmetic *w, const curve_family_point *point) {
    if (mpz_sgn(point->v[0])) return 0;
    curve_family_sum(w, w->scratch[19], point->v[1], point->v[2]);
    return !mpz_sgn(w->scratch[19]);
}

static void curve_family_hessian_add(curve_family_arithmetic *w, curve_family_point *out,
                            const curve_family_point *left, curve_family_point *right,
                            unsigned negative) {
    mpz_t *s = w->scratch;
    if (curve_family_hessian_identity(w, left)) {
        /* A negative addend is represented by swapping its Y/Z coordinates. */
        if (!negative) { curve_family_point_copy(out, right); return; }
        mpz_set(s[20], right->v[0]);
        mpz_set(s[21], right->v[2]);
        mpz_set(s[22], right->v[1]);
        curve_family_point_commit(out, s + 20, 0);
        return;
    }
    if (curve_family_hessian_identity(w, right)) {
        curve_family_point_copy(out, left);
        return;
    }
    mpz_srcptr x = left->v[0], y = left->v[1], z = left->v[2];
    mpz_srcptr u = right->v[0], v = right->v[negative ? 2 : 1];
    mpz_srcptr q = right->v[negative ? 1 : 2];
    if (mpz_cmp_ui(q, 1)) {
        curve_family_multiply(w, s[0], x, q); curve_family_multiply(w, s[1], z, q);
    } else { mpz_set(s[0], x); mpz_set(s[1], z); }
    curve_family_multiply(w, s[2], y, u);
    curve_family_multiply(w, s[3], y, v);
    curve_family_multiply(w, s[4], z, v);
    if (!right->cached_ready || !w->cached_addends) {
        curve_family_multiply(w, right->cached[0], w->a, u);
        right->cached_ready = 1;
    }
    curve_family_multiply(w, s[5], x, right->cached[0]);
    if (!w->fast) {
        curve_family_multiply(w, s[20], s[0], s[1]);
        curve_family_multiply(w, s[6], s[2], s[3]);
        curve_family_difference(w, s[20], s[20], s[6]);
        curve_family_multiply(w, s[21], s[3], s[4]);
        curve_family_multiply(w, s[6], s[5], s[0]);
        curve_family_difference(w, s[21], s[21], s[6]);
        curve_family_multiply(w, s[22], s[5], s[2]);
        curve_family_multiply(w, s[6], s[1], s[4]);
        curve_family_difference(w, s[22], s[22], s[6]);
    } else {
        curve_family_sum(w, s[6], s[3], s[1]);
        curve_family_difference(w, s[7], s[0], s[2]);
        curve_family_multiply(w, s[8], s[6], s[7]); /* G */
        curve_family_difference(w, s[6], s[3], s[1]);
        curve_family_sum(w, s[7], s[0], s[2]);
        curve_family_multiply(w, s[9], s[6], s[7]); /* H */
        curve_family_sum(w, s[6], s[3], s[5]);
        curve_family_difference(w, s[7], s[0], s[4]);
        curve_family_multiply(w, s[10], s[6], s[7]); /* J */
        curve_family_difference(w, s[6], s[3], s[5]);
        curve_family_sum(w, s[7], s[0], s[4]);
        curve_family_multiply(w, s[11], s[6], s[7]); /* K */
        curve_family_difference(w, s[20], s[8], s[9]);
        curve_family_difference(w, s[21], s[11], s[10]);
        curve_family_sum(w, s[22], s[10], s[11]);
        curve_family_difference(w, s[22], s[22], s[8]);
        curve_family_difference(w, s[22], s[22], s[9]);
        curve_family_difference(w, s[6], s[1], s[5]);
        curve_family_sum(w, s[7], s[2], s[4]);
        curve_family_multiply(w, s[6], s[6], s[7]);
        curve_family_scale(w, s[6], s[6], 2);
        curve_family_difference(w, s[22], s[22], s[6]);
    }
    curve_family_point_commit(out, s + 20, 0);
}

static void curve_family_hessian_double(curve_family_arithmetic *w, curve_family_point *out,
                               const curve_family_point *point) {
    mpz_t *s = w->scratch;
    mpz_srcptr x = point->v[0], y = point->v[1], z = point->v[2];
    if (!w->fast) {
        curve_family_multiply(w, s[0], x, x);
        curve_family_multiply(w, s[0], s[0], x);
        curve_family_multiply(w, s[0], s[0], w->a);
        curve_family_multiply(w, s[1], y, y);
        curve_family_multiply(w, s[1], s[1], y);
        curve_family_multiply(w, s[2], z, z);
        curve_family_multiply(w, s[2], s[2], z);
        curve_family_difference(w, s[3], s[1], s[2]);
        curve_family_multiply(w, s[20], x, s[3]);
        curve_family_difference(w, s[3], s[0], s[1]);
        curve_family_multiply(w, s[21], z, s[3]);
        curve_family_difference(w, s[3], s[2], s[0]);
        curve_family_multiply(w, s[22], y, s[3]);
    } else {
        curve_family_sum(w, s[0], y, z); /* r */
        curve_family_difference(w, s[1], y, z); /* s */
        curve_family_multiply(w, s[2], s[0], s[0]); /* t */
        curve_family_multiply(w, s[3], s[1], s[1]); /* u */
        curve_family_scale(w, s[4], s[3], 3);
        curve_family_sum(w, s[4], s[2], s[4]); /* v */
        curve_family_scale(w, s[5], s[2], 3);
        curve_family_sum(w, s[5], s[5], s[3]); /* w */
        curve_family_multiply(w, s[6], s[0], s[4]); /* c */
        curve_family_multiply(w, s[7], s[1], s[5]); /* dd */
        curve_family_difference(w, s[8], s[5], s[4]);
        curve_family_multiply(w, s[8], s[8], x);
        curve_family_multiply(w, s[8], s[8], w->d);
        curve_family_scale(w, s[9], s[6], 3);
        curve_family_difference(w, s[9], s[9], s[8]); /* e */
        curve_family_multiply(w, s[20], x, s[7]);
        curve_family_scale(w, s[20], s[20], 2);
        mpz_neg(s[20], s[20]); curve_family_reduce(w, s[20]);
        curve_family_sum(w, s[10], s[7], s[9]);
        curve_family_multiply(w, s[21], s[10], z);
        curve_family_difference(w, s[10], s[7], s[9]);
        curve_family_multiply(w, s[22], s[10], y);
    }
    curve_family_point_commit(out, s + 20, 0);
}

static void curve_family_hessian_triple(curve_family_arithmetic *w, curve_family_point *out,
                               const curve_family_point *point) {
    mpz_t *s = w->scratch;
    mpz_srcptr x = point->v[0], y = point->v[1], z = point->v[2];
    curve_family_multiply(w, s[0], x, x);
    curve_family_multiply(w, s[0], s[0], x);
    curve_family_multiply(w, s[0], s[0], w->a); /* u */
    curve_family_multiply(w, s[1], y, y);
    curve_family_multiply(w, s[1], s[1], y); /* v */
    curve_family_multiply(w, s[2], z, z);
    curve_family_multiply(w, s[2], s[2], z); /* w */
    curve_family_difference(w, s[3], s[0], s[1]);
    curve_family_multiply(w, s[3], s[3], s[3]); /* aa */
    curve_family_difference(w, s[4], s[0], s[2]);
    curve_family_multiply(w, s[4], s[4], s[4]); /* bb */
    curve_family_difference(w, s[5], s[1], s[2]);
    curve_family_multiply(w, s[5], s[5], s[5]); /* cc */
    curve_family_sum(w, s[6], s[3], s[5]); /* dd */
    curve_family_sum(w, s[7], s[3], s[4]); /* e */
    curve_family_sum(w, s[8], s[0], s[1]);
    curve_family_sum(w, s[8], s[8], s[2]);
    curve_family_sum(w, s[9], s[4], s[6]);
    curve_family_multiply(w, s[20], s[8], s[9]);
    curve_family_multiply(w, s[20], s[20], w->inverse_d);
    curve_family_multiply(w, s[21], s[0], s[5]);
    curve_family_scale(w, s[21], s[21], 2);
    curve_family_difference(w, s[8], s[5], s[7]);
    curve_family_multiply(w, s[8], s[1], s[8]);
    curve_family_difference(w, s[21], s[21], s[8]);
    curve_family_multiply(w, s[22], s[1], s[4]);
    curve_family_scale(w, s[22], s[22], 2);
    curve_family_difference(w, s[8], s[4], s[6]);
    curve_family_multiply(w, s[8], s[0], s[8]);
    curve_family_difference(w, s[22], s[22], s[8]);
    curve_family_point_commit(out, s + 20, 0);
}

/* Membership is independent of affine-chart and component-factor checks. */
static int curve_family_membership(curve_family_arithmetic *w, const curve_family_point *point) {
    mpz_t *s = w->scratch;
    unsigned fields = w->model == 0 && point->extended ? 4 : 3;
    unsigned nonzero = 0;
    for (unsigned i = 0; i < fields; ++i) nonzero |= !!mpz_sgn(point->v[i]);
    if (!nonzero) return -1;
    mpz_srcptr x = point->v[0], y = point->v[1], z = point->v[2];
    curve_family_multiply(w, s[0], x, x);
    curve_family_multiply(w, s[1], y, y);
    curve_family_multiply(w, s[2], z, z);
    curve_family_multiply(w, s[0], s[0], w->a);
    if (w->model == 0) {
        if (point->extended) {
            curve_family_multiply(w, s[3], x, y);
            curve_family_multiply(w, s[4], z, point->v[3]);
            if (mpz_cmp(s[3], s[4])) return -1;
            curve_family_sum(w, s[3], s[0], s[1]);
            curve_family_difference(w, s[3], s[3], s[2]);
            curve_family_multiply(w, s[4], point->v[3], point->v[3]);
            curve_family_multiply(w, s[4], s[4], w->d);
            curve_family_difference(w, s[3], s[3], s[4]);
        } else {
            curve_family_sum(w, s[3], s[0], s[1]);
            curve_family_multiply(w, s[3], s[3], s[2]);
            curve_family_multiply(w, s[4], s[2], s[2]);
            curve_family_difference(w, s[3], s[3], s[4]);
            curve_family_multiply(w, s[4], x, x);
            curve_family_multiply(w, s[4], s[4], s[1]);
            curve_family_multiply(w, s[4], s[4], w->d);
            curve_family_difference(w, s[3], s[3], s[4]);
        }
    } else {
        curve_family_multiply(w, s[0], s[0], x);
        curve_family_multiply(w, s[1], s[1], y);
        curve_family_multiply(w, s[2], s[2], z);
        curve_family_sum(w, s[3], s[0], s[1]);
        curve_family_sum(w, s[3], s[3], s[2]);
        curve_family_multiply(w, s[4], x, y);
        curve_family_multiply(w, s[4], s[4], z);
        curve_family_multiply(w, s[4], s[4], w->d);
        curve_family_difference(w, s[3], s[3], s[4]);
    }
    return mpz_sgn(s[3]) ? -1 : 0;
}

/* Proper coordinate factors precede a global chart failure, as in Python.
 * Return 0=valid, 1=proper factor, 2=exceptional chart, -1=bad membership.
 */
static int curve_family_point_check(curve_family_arithmetic *w, const curve_family_point *point,
                           mpz_ptr factor) {
    mpz_t *s = w->scratch;
    unsigned fields = w->model == 0 && point->extended ? 4 : 3;
    for (unsigned i = 0; i < fields; ++i) {
        mpz_gcd(s[0], point->v[i], w->arithmetic->n);
        if (mpz_cmp_ui(s[0], 1) > 0 &&
            mpz_cmp(s[0], w->arithmetic->n) < 0) {
            mpz_set(factor, s[0]); return 1;
        }
    }
    mpz_gcd(s[0], point->v[2], w->arithmetic->n);
    if (mpz_cmp_ui(s[0], 1)) return 2;
    return curve_family_membership(w, point);
}

/* Status: 0 empty, 1 running, 2 checked point, 3 proper factor,
 * 4 exceptional chart (caller must replay), 5 cancelled, 6 bad membership,
 * 8 checked fused Edwards XZ output (fields 0,1 only).
 * A context borrows both its ordinary arithmetic owner and registered program.
 * The adapter destroys this context before either borrowed object.
 */
typedef struct curve_family_scheduled_state curve_family_scheduled_state;
typedef struct curve_family_auxiliary_state curve_family_auxiliary_state;
typedef struct curve_family_construction_state curve_family_construction_state;
typedef struct curve_family_differential_state curve_family_differential_state;
typedef struct curve_family_kummer_state curve_family_kummer_state;
typedef struct curve_family_models_state curve_family_models_state;
typedef struct curve_family_recovery_state curve_family_recovery_state;
typedef struct curve_family_checks_state curve_family_checks_state;
typedef struct curve_family_pairs_state curve_family_pairs_state;
typedef struct curve_family_sequence_state curve_family_sequence_state;
static void curve_family_sequence_free(ecm_curve_family_context *context);
static void curve_family_sequence_abort(ecm_curve_family_context *context);
static int curve_family_sequence_active(const ecm_curve_family_context *context);
static int curve_family_sequence_action(ecm_curve_family_context *context);
static size_t curve_family_sequence_position(const ecm_curve_family_context *context);
static void curve_family_pairs_free(ecm_curve_family_context *context);
static void curve_family_pairs_abort(ecm_curve_family_context *context);
static int curve_family_pairs_active(const ecm_curve_family_context *context);
static int curve_family_pairs_action(ecm_curve_family_context *context);
static void curve_family_scheduled_free(ecm_curve_family_context *context);
static void curve_family_scheduled_abort(ecm_curve_family_context *context);
static int curve_family_scheduled_active(const ecm_curve_family_context *context);
static int curve_family_scheduled_action(ecm_curve_family_context *context);
static void curve_family_auxiliary_free(ecm_curve_family_context *context);
static void curve_family_auxiliary_abort(ecm_curve_family_context *context);
static int curve_family_auxiliary_active(const ecm_curve_family_context *context);
static int curve_family_auxiliary_action(ecm_curve_family_context *context);
static void curve_family_construction_free(ecm_curve_family_context *context);
static void curve_family_construction_abort(ecm_curve_family_context *context);
static int curve_family_construction_active(const ecm_curve_family_context *context);
static int curve_family_construction_action(ecm_curve_family_context *context);
static void curve_family_differential_free(ecm_curve_family_context *context);
static void curve_family_differential_abort(ecm_curve_family_context *context);
static int curve_family_differential_active(const ecm_curve_family_context *context);
static int curve_family_differential_action(ecm_curve_family_context *context);
static void curve_family_kummer_free(ecm_curve_family_context *context);
static void curve_family_kummer_abort(ecm_curve_family_context *context);
static int curve_family_kummer_active(const ecm_curve_family_context *context);
static int curve_family_kummer_action(ecm_curve_family_context *context);
static void curve_family_models_free(ecm_curve_family_context *context);
static void curve_family_models_abort(ecm_curve_family_context *context);
static int curve_family_models_active(const ecm_curve_family_context *context);
static int curve_family_models_action(ecm_curve_family_context *context);
static void curve_family_recovery_free(ecm_curve_family_context *context);
static void curve_family_recovery_abort(ecm_curve_family_context *context);
static int curve_family_recovery_active(const ecm_curve_family_context *context);
static int curve_family_recovery_action(ecm_curve_family_context *context);
static void curve_family_checks_free(ecm_curve_family_context *context);

struct ecm_curve_family_context {
    curve_family_arithmetic math;
    curve_family_point *points, temporary;
    unsigned capacity, flags, normalized, guard_count, cancel_after, mapped;
    mpz_t guards[CURVE_FAMILY_GUARDS], product, factor, prefixes[64], reciprocal;
    ecm_curve_family_program *program;
    curve_family_scheduled_state *scheduled;
    curve_family_auxiliary_state *auxiliary;
    curve_family_construction_state *construction;
    curve_family_differential_state *differential;
    curve_family_kummer_state *kummer;
    curve_family_models_state *models;
    curve_family_recovery_state *recovery;
    curve_family_checks_state *checks;
    curve_family_pairs_state *pairs;
    curve_family_sequence_state *sequence;
    unsigned construction_cancel_phase;
    ecm_curve_family_info info;
    atomic_uint cancel;
};

static void curve_family_point_init(curve_family_point *point) {
    for (unsigned i = 0; i < 4; ++i) mpz_init(point->v[i]);
    for (unsigned i = 0; i < 4; ++i) mpz_init(point->cached[i]);
    point->extended = point->cached_ready = 0;
}

static void curve_family_point_clear(curve_family_point *point) {
    for (unsigned i = 0; i < 4; ++i) mpz_clear(point->v[i]);
    for (unsigned i = 0; i < 4; ++i) mpz_clear(point->cached[i]);
}

static int curve_family_points_reserve(ecm_curve_family_context *context, unsigned count) {
    if (count <= context->capacity) return 0;
    curve_family_point *points = calloc(count, sizeof(*points));
    if (!points) return -2;
    for (unsigned i = 0; i < count; ++i) curve_family_point_init(points + i);
    for (unsigned i = 0; i < context->capacity; ++i)
        curve_family_point_clear(context->points + i);
    free(context->points);
    context->points = points;
    context->capacity = count;
    return 0;
}

ecm_curve_family_context *ecm_curve_family_create(ecm_context *arithmetic) {
    if (!arithmetic || ecm_ready(arithmetic)) return NULL;
    ecm_curve_family_context *context = calloc(1, sizeof(*context));
    if (!context) return NULL;
    context->math.arithmetic = arithmetic;
    mpz_inits(context->math.a, context->math.d, context->math.inverse_d,
              context->math.inverse_modulus, context->math.inverse_parameter,
              context->math.proved_inverse,
              context->product, context->factor, context->reciprocal, NULL);
    for (unsigned i = 0; i < 24; ++i) mpz_init(context->math.scratch[i]);
    for (unsigned i = 0; i < CURVE_FAMILY_GUARDS; ++i) mpz_init(context->guards[i]);
    for (unsigned i = 0; i < 64; ++i) mpz_init(context->prefixes[i]);
    curve_family_point_init(&context->temporary);
    atomic_init(&context->cancel, 0);
    return context;
}

void ecm_curve_family_destroy(ecm_curve_family_context *context) {
    if (!context) return;
    curve_family_sequence_free(context);
    curve_family_pairs_free(context);
    curve_family_checks_free(context);
    curve_family_recovery_free(context);
    curve_family_models_free(context);
    curve_family_kummer_free(context);
    curve_family_differential_free(context);
    curve_family_construction_free(context);
    curve_family_auxiliary_free(context);
    curve_family_scheduled_free(context);
    if (context->program) atomic_fetch_sub(&context->program->borrowers, 1);
    for (unsigned i = 0; i < context->capacity; ++i)
        curve_family_point_clear(context->points + i);
    free(context->points);
    curve_family_point_clear(&context->temporary);
    for (unsigned i = 0; i < 24; ++i) mpz_clear(context->math.scratch[i]);
    for (unsigned i = 0; i < CURVE_FAMILY_GUARDS; ++i) mpz_clear(context->guards[i]);
    for (unsigned i = 0; i < 64; ++i) mpz_clear(context->prefixes[i]);
    mpz_clears(context->math.a, context->math.d, context->math.inverse_d,
               context->math.inverse_modulus, context->math.inverse_parameter,
               context->math.proved_inverse,
               context->product, context->factor, context->reciprocal, NULL);
    free(context);
}

static int curve_family_check(ecm_curve_family_context *context, const curve_family_point *point) {
    context->info.work += 16;
    int status = curve_family_point_check(&context->math, point, context->factor);
    if (status) context->info.status = status == 1 ? 3 : status == 2 ? 4 : 6;
    return status;
}

static int curve_family_guard_flush(ecm_curve_family_context *context) {
    unsigned count = context->guard_count;
    if (!count) return 0;
    mpz_set_ui(context->product, 1);
    for (unsigned i = 0; i < count; ++i)
        curve_family_multiply(&context->math, context->product,
                     context->product, context->guards[i]);
    mpz_ptr divisor = context->math.scratch[18];
    mpz_srcptr n = context->math.arithmetic->n;
    ++context->info.work;
    mpz_gcd(divisor, context->product, n);
    if (mpz_cmp_ui(divisor, 1) > 0 && mpz_cmp(divisor, n) < 0) {
        mpz_set(context->factor, divisor);
        context->info.status = 3;
        return 1;
    }
    if (!mpz_cmp(divisor, n)) {
        /* Saturation never discards earlier components or reverses replay. */
        for (unsigned i = 0; i < count; ++i) {
            ++context->info.work;
            mpz_gcd(divisor, context->guards[i], n);
            if (mpz_cmp_ui(divisor, 1) > 0 && mpz_cmp(divisor, n) < 0) {
                mpz_set(context->factor, divisor);
                context->info.status = 3;
                return 1;
            }
        }
        context->info.status = 4;
        return 1;
    }
    context->guard_count = 0;
    return 0;
}

static int curve_family_guard_add(ecm_curve_family_context *context, mpz_srcptr value) {
    mpz_set(context->guards[context->guard_count++], value);
    /* Charge retained components immediately, including interrupted calls. */
    ++context->info.work;
    return context->guard_count == CURVE_FAMILY_GUARDS ? curve_family_guard_flush(context) : 0;
}

static int curve_family_accept(ecm_curve_family_context *context, const curve_family_point *point) {
    if (!(context->flags & CURVE_FAMILY_POOLED)) return curve_family_check(context, point);
    unsigned count = !context->math.model && point->extended ? 4 : 3;
    for (unsigned i = 0; i < count; ++i)
        if (curve_family_guard_add(context, point->v[i])) return 1;
    return 0;
}

static int curve_family_unit(ecm_curve_family_context *context, mpz_srcptr value) {
    mpz_ptr divisor = context->math.scratch[18];
    mpz_srcptr n = context->math.arithmetic->n;
    ++context->info.work;
    mpz_gcd(divisor, value, n);
    if (!mpz_cmp_ui(divisor, 1)) return 0;
    context->info.status = mpz_cmp(divisor, n) ? 3 : 4;
    if (context->info.status == 3) mpz_set(context->factor, divisor);
    return 1;
}

static int curve_family_normalize(ecm_curve_family_context *context,
                         const unsigned short *slots, size_t count,
                         unsigned inverse_first) {
    curve_family_arithmetic *w = &context->math;
    mpz_srcptr n = w->arithmetic->n;
    unsigned saturated = 0;
    for (size_t i = 0; i < count; ++i) {
        if (curve_family_unit(context, context->points[slots[i]].v[2])) {
            if (context->info.status == 3) return 1;
            saturated = 1;
        }
    }
    if (saturated) return 1;
    context->info.status = 1;
    mpz_set_ui(context->product, 1);
    for (size_t i = 0; i < count; ++i) {
        mpz_set(context->prefixes[i], context->product);
        curve_family_multiply(w, context->product, context->product,
                     context->points[slots[i]].v[2]);
    }
    context->info.work += mpz_sizeinbase(n, 2) + 7 * count;
    if (!inverse_first && curve_family_unit(context, context->product)) return 1;
    if (!mpz_invert(context->reciprocal, context->product, n)) {
        context->info.status = 6; /* The unit proof above must suffice. */
        return 1;
    }
    for (size_t i = count; i-- > 0;) {
        curve_family_point *point = context->points + slots[i];
        curve_family_multiply(w, w->scratch[17], context->reciprocal,
                     context->prefixes[i]);
        curve_family_multiply(w, context->reciprocal, context->reciprocal, point->v[2]);
        unsigned fields = !w->model && point->extended ? 4 : 3;
        for (unsigned j = 0; j < fields; ++j)
            curve_family_multiply(w, point->v[j], point->v[j], w->scratch[17]);
        point->cached_ready = 0;
    }
    return 0;
}

/* Other curve-package tasks share inverse_d scratch. The proof cache
 * therefore owns a separate value and binds both the actual modulus and
 * centered parameter. */
static int curve_family_hessian_inverse(ecm_curve_family_context *context) {
    curve_family_arithmetic *w = &context->math;
    mpz_srcptr n = w->arithmetic->n;
    if (w->inverse_ready && !mpz_cmp(w->inverse_modulus, n) &&
        !mpz_cmp(w->inverse_parameter, w->d)) {
        mpz_set(w->inverse_d, w->proved_inverse);
        return 0;
    }
    if (curve_family_unit(context, w->d)) return 1;
    context->info.work += mpz_sizeinbase(n, 2);
    if (!mpz_invert(w->inverse_d, w->d, n)) {
        context->info.status = 6;
        return 1;
    }
    mpz_set(w->inverse_modulus, n);
    mpz_set(w->inverse_parameter, w->d);
    mpz_set(w->proved_inverse, w->inverse_d);
    w->inverse_ready = 1;
    return 0;
}

static int curve_family_full_input(ecm_curve_family_context *context) {
    curve_family_arithmetic *w = &context->math;
    curve_family_point *base = context->points;
    if (curve_family_membership(w, base)) {
        context->info.status = 0;
        return -1;
    }
    unsigned fields = w->model ? 3 : 4;
    for (unsigned i = 0; i < fields; ++i)
        if (curve_family_guard_add(context, base->v[i])) return 0;
    if (context->flags & CURVE_FAMILY_AFFINE) {
        unsigned short slot = 0;
        if (curve_family_normalize(context, &slot, 1, 1)) return 0;
    }
    if (w->model) curve_family_hessian_inverse(context);
    return 0;
}

int ecm_curve_family_begin(ecm_curve_family_context *context, ecm_curve_family_program *program,
                 ecm_value n, ecm_value a, ecm_value d,
                 const ecm_value *point, unsigned flags) {
    if (!context || !program || !point || context->info.status == 1 ||
        flags & ~127u || (program->model && (flags & CURVE_FAMILY_FINAL)) ||
        !!(flags & CURVE_FAMILY_FAST) != program->native_tripling ||
        !canonical(n, 128) || !canonical(a, 128) || !canonical(d, 128) ||
        ecm_ready(context->math.arithmetic)) return -1;
    unsigned fields = program->model ? 3 : 4;
    for (unsigned i = 0; i < fields; ++i)
        if (!canonical(point[i], 128)) return -1;
    if (curve_family_points_reserve(context, program->slots)) return -2;
    curve_family_sequence_abort(context);
    curve_family_pairs_abort(context);
    curve_family_recovery_abort(context);
    curve_family_models_abort(context);
    curve_family_kummer_abort(context);
    curve_family_differential_abort(context);
    curve_family_construction_abort(context);
    curve_family_auxiliary_abort(context);
    curve_family_scheduled_abort(context);
    if (context->program) atomic_fetch_sub(&context->program->borrowers, 1);
    atomic_fetch_add(&program->borrowers, 1);
    context->program = program;
    memset(&context->info, 0, sizeof(context->info));
    context->info.status = 1; context->info.model = program->model;
    context->info.instructions = program->size / 8;
    context->info.work = 64 + context->info.instructions + 1;
    context->flags = flags; context->normalized = context->guard_count = 0;
    context->mapped = 0;
    atomic_store(&context->cancel, 0);
    mpz_set_ui(context->factor, 0);
    curve_family_arithmetic *w = &context->math;
    import_value(w->arithmetic->n, n);
    mpz_srcptr modulus = w->arithmetic->n;
    if (mpz_cmp_ui(modulus, 3) < 0 || !mpz_odd_p(modulus)) {
        context->info.status = 0; return -1;
    }
    import_value(w->a, a); import_value(w->d, d);
    if (mpz_cmp(w->a, modulus) >= 0 || mpz_cmp(w->d, modulus) >= 0) {
        context->info.status = 0; return -1;
    }
    w->model = program->model; w->fast = !!(flags & CURVE_FAMILY_FAST);
    w->coefficient_free = !!(flags & CURVE_FAMILY_COEFFICIENT_FREE);
    w->cached_addends = !!(flags & CURVE_FAMILY_CACHED);
    w->direct = 0;
    curve_family_point *base = context->points;
    for (unsigned i = 0; i < fields; ++i) {
        import_value(base->v[i], point[i]);
        if (mpz_cmp(base->v[i], modulus) >= 0) {
            context->info.status = 0; return -1;
        }
    }
    base->extended = !w->model;
    if (w->model) mpz_set_ui(base->v[3], 0);
    for (unsigned i = 0; i < context->capacity; ++i)
        context->points[i].cached_ready = 0;
    /* Keep small signed coefficients small through all resident arithmetic. */
    mpz_fdiv_q_2exp(w->scratch[0], modulus, 1);
    if (mpz_cmp(w->a, w->scratch[0]) > 0) mpz_sub(w->a, w->a, modulus);
    if (mpz_cmp(w->d, w->scratch[0]) > 0) mpz_sub(w->d, w->d, modulus);
    return curve_family_full_input(context);
}

static int curve_family_full_action(ecm_curve_family_context *context) {
    ecm_curve_family_program *program = context->program;
    if (!context->normalized && (context->flags & CURVE_FAMILY_NORMALIZE) &&
        context->info.position == program->normalize_at &&
        context->info.position < context->info.instructions) {
        context->normalized = 1;
        if (curve_family_guard_flush(context) ||
            (program->normalize_count &&
             curve_family_normalize(context, program->normalize,
                            program->normalize_count, 1)))
            return 1;
    }
    if (context->info.position == context->info.instructions) {
        curve_family_point *output = context->points + program->output;
        if (curve_family_guard_flush(context)) return 1;
        if (!context->mapped && curve_family_check(context, output)) return 1;
        if (context->flags & CURVE_FAMILY_FINAL) {
            if (!context->mapped) {
                /* Scalar-one or an output that precedes the last action
                 * retains the checked full-point map rather than fusing. */
                curve_family_sum(&context->math, context->math.scratch[20],
                         output->v[2], output->v[1]);
                curve_family_difference(&context->math, context->math.scratch[21],
                                output->v[2], output->v[1]);
                mpz_set(output->v[0], context->math.scratch[20]);
                mpz_set(output->v[1], context->math.scratch[21]);
                context->mapped = 1;
            }
            unsigned saturated = 0;
            for (unsigned i = 0; i < 2; ++i) {
                if (curve_family_unit(context, output->v[i])) {
                    if (context->info.status == 3) return 1;
                    if (i == 1) saturated = 1;
                }
            }
            context->info.status = saturated ? 4 : 8;
            return 1;
        }
        context->info.output_extended = output->extended;
        context->info.status = 2;
        return 1;
    }
    const unsigned char *code = program->code + 8 * context->info.position;
    unsigned dest = curve_family_u16(code), left = curve_family_u16(code + 2);
    unsigned right = curve_family_u16(code + 4), op = code[6], extended = code[7];
    curve_family_arithmetic *w = &context->math;
    curve_family_point *out = context->points + dest, *input = context->points + left;
    curve_family_point *addend = context->points + right;
    w->direct = !!(context->flags & CURVE_FAMILY_FINAL) &&
                context->info.position + 1 == context->info.instructions &&
                dest == program->output;
    context->info.work += 32;
    if (op == 2) {
        if (w->model) curve_family_hessian_double(w, out, input);
        else curve_family_edwards_double(w, out, input, extended);
        ++context->info.doubles;
    } else if (op == 3) {
        if (w->fast) {
            if (w->model) curve_family_hessian_triple(w, out, input);
            else curve_family_edwards_triple(w, out, input, extended);
        } else {
            curve_family_point *twice = &context->temporary;
            unsigned direct = w->direct;
            w->direct = 0;
            if (w->model) curve_family_hessian_double(w, twice, input);
            else curve_family_edwards_double(w, twice, input, 1);
            if (curve_family_accept(context, twice)) return 1;
            w->direct = direct;
            if (w->model) curve_family_hessian_add(w, out, twice, input, 0);
            else curve_family_edwards_add(w, out, twice, input, 0, extended);
        }
        ++context->info.triples;
    } else {
        if (w->model) curve_family_hessian_add(w, out, input, addend, op == 5);
        else curve_family_edwards_add(w, out, input, addend, op == 5, extended);
        ++context->info.additions;
    }
    ++context->info.position;
    if (w->direct) {
        context->mapped = 1;
        unsigned first = op == 3 && w->fast ? 9 : 4;
        for (unsigned i = first; i < first + 4; ++i)
            if (curve_family_guard_add(context, w->scratch[i])) return 1;
        return 0;
    }
    return curve_family_accept(context, out);
}

int ecm_curve_family_step(ecm_curve_family_context *context, unsigned milliseconds,
                unsigned actions) {
    if (!context || (!context->program && !curve_family_scheduled_active(context) &&
                     !curve_family_auxiliary_active(context) &&
                     !curve_family_construction_active(context) &&
                     !curve_family_differential_active(context) &&
                     !curve_family_kummer_active(context) &&
                     !curve_family_models_active(context) &&
                     !curve_family_recovery_active(context) &&
                     !curve_family_pairs_active(context)) ||
        !milliseconds || milliseconds > 5 ||
        !actions || actions > ecm_slice_actions()) return -1;
    if (context->info.status != 1)
        return context->info.status == 5 ? -3 : context->info.status >= 2 ? 1 : -1;
    ++context->info.calls;
    uint64_t now = nanoseconds(NULL, CLOCK_MONOTONIC);
    if (!now) return -1;
    uint64_t end = now + (uint64_t)milliseconds * 1000000u;
    for (unsigned i = 0; i < actions; ++i) {
        if (atomic_load(&context->cancel) ||
            (context->cancel_after &&
             curve_family_sequence_position(context) >= context->cancel_after)) {
            context->info.status = 5;
            return -3;
        }
        int complete = curve_family_sequence_active(context) ? curve_family_sequence_action(context) :
                       curve_family_pairs_active(context) ? curve_family_pairs_action(context) :
                       curve_family_recovery_active(context) ? curve_family_recovery_action(context) :
                       curve_family_models_active(context) ? curve_family_models_action(context) :
                       curve_family_kummer_active(context) ? curve_family_kummer_action(context) :
                       curve_family_differential_active(context) ? curve_family_differential_action(context) :
                       curve_family_construction_active(context) ? curve_family_construction_action(context) :
                       curve_family_auxiliary_active(context) ? curve_family_auxiliary_action(context) :
                       curve_family_scheduled_active(context) ? curve_family_scheduled_action(context) :
                                                     curve_family_full_action(context);
        if (complete) return 1;
        now = nanoseconds(NULL, CLOCK_MONOTONIC);
        if (!now) return -1;
        if (now >= end) break;
    }
    return 0;
}

int ecm_curve_family_info_get(const ecm_curve_family_context *context, ecm_curve_family_info *info) {
    if (!context || !info) return -1;
    *info = context->info;
    return 0;
}

int ecm_curve_family_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out) {
    if (!context || !out || !context->program || field > 7 ||
        (context->info.status != 2 && context->info.status != 3 &&
         context->info.status != 8 && field < 5))
        return -1;
    if (field < 4) {
        if (context->info.status == 8) {
            if (field > 1) return -1;
        } else if (context->info.status != 2 ||
            (field == 3 && (!context->info.output_extended || context->math.model)))
            return -1;
        export_value(out->data, &out->size,
                     context->points[context->program->output].v[field]);
    } else if (field == 4) {
        if (context->info.status != 3) return -1;
        export_value(out->data, &out->size, context->factor);
    } else {
        mpz_t value;
        mpz_init(value);
        mpz_set(value, field == 5 ? context->math.a : field == 6 ?
                        context->math.d : context->math.arithmetic->n);
        mpz_mod(value, value, context->math.arithmetic->n);
        if (field == 7) mpz_set(value, context->math.arithmetic->n);
        export_value(out->data, &out->size, value);
        mpz_clear(value);
    }
    return 0;
}

void ecm_curve_family_cancel(ecm_curve_family_context *context) {
    if (context) atomic_store(&context->cancel, 1);
}

void ecm_curve_family_abort(ecm_curve_family_context *context) {
    if (!context) return;
    curve_family_sequence_abort(context);
    curve_family_pairs_abort(context);
    curve_family_recovery_abort(context);
    curve_family_models_abort(context);
    curve_family_kummer_abort(context);
    curve_family_differential_abort(context);
    curve_family_construction_abort(context);
    curve_family_auxiliary_abort(context);
    curve_family_scheduled_abort(context);
    if (context->program) atomic_fetch_sub(&context->program->borrowers, 1);
    context->program = NULL;
    memset(&context->info, 0, sizeof(context->info));
    context->guard_count = 0;
}

int ecm_curve_family_faults(ecm_curve_family_context *context, unsigned cancel_after_actions) {
    if (!context || cancel_after_actions > 3u * 512001u + 128u) return -1;
    context->cancel_after = cancel_after_actions;
    return 0;
}

#include "curve_family_scheduled.c"
#include "curve_family_auxiliary.c"
#include "curve_family_construction.c"
#include "curve_family_differential.c"
#include "curve_family_kummer.c"
#include "curve_family_models.c"
#include "curve_family_recovery.c"
#include "curve_family_continuation.c"
#include "curve_family_checks.c"
#include "curve_family_pairs.c"
#include "curve_family_sequence.c"
