/* Feature-specific curve-package full-point arithmetic over ordinary GMP.
 * Included by packet.c only for the explicit curve-package build. No
 * Python APIs or global scratch. */

#define F2_MAX_NODES 2048u
#define F2_GUARDS 256u
#define F2_FAST 1u
#define F2_COEFFICIENT_FREE 2u
#define F2_CACHED 4u
#define F2_POOLED 8u
#define F2_AFFINE 16u
#define F2_NORMALIZE 32u
#define F2_FINAL 64u

struct b4_f2_program {
    mpz_t scalar;
    unsigned char *code;
    size_t size, normalize_at, normalize_count;
    unsigned short *normalize;
    unsigned slots, output, model, native_tripling;
    atomic_uint borrowers;
};

static unsigned f2_u16(const unsigned char *p) {
    return (unsigned)p[0] | ((unsigned)p[1] << 8);
}

unsigned b4_f2_abi(void) { return 1; }

int b4_f2_program_create(b4_f2_program **out, b4_value scalar,
                          const unsigned char *code, size_t size,
                          unsigned slots, unsigned output, unsigned model,
                          unsigned native_tripling, size_t normalize_at,
                          const unsigned short *normalize, size_t count) {
    if (!out) return -1;
    *out = NULL;
    if (!canonical(scalar, 64) || size % 8 || size > F2_MAX_NODES * 8 ||
        (size && !code) || !slots || slots > F2_MAX_NODES + 1 ||
        output >= slots || model > 1 || native_tripling > 1 ||
        normalize_at > size / 8 || count > 64 || (count && !normalize))
        return -1;
    b4_f2_program *program = calloc(1, sizeof(*program));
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
        unsigned dest = f2_u16(p), left = f2_u16(p + 2);
        unsigned right = f2_u16(p + 4), op = p[6], flags = p[7];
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

int b4_f2_program_destroy(b4_f2_program *program) {
    if (!program) return 0;
    if (atomic_load(&program->borrowers)) return -1;
    mpz_clear(program->scalar);
    free(program->code); free(program->normalize); free(program);
    return 0;
}

typedef struct {
    mpz_t v[4], cached[4];
    unsigned extended, cached_ready;
} f2_point;

typedef struct {
    b4_context *arithmetic;
    mpz_t a, d, inverse_d, scratch[24];
    mpz_t inverse_modulus, inverse_parameter, proved_inverse;
    unsigned inverse_ready;
    unsigned model, fast, coefficient_free, cached_addends, direct;
} f2_arithmetic;

static void f2_multiply(f2_arithmetic *w, mpz_ptr out,
                         mpz_srcptr a, mpz_srcptr b) {
    modular_product(w->arithmetic, out, a, b);
}

static void f2_reduce(f2_arithmetic *w, mpz_ptr out) {
    mpz_mod(out, out, w->arithmetic->n);
}

static void f2_sum(f2_arithmetic *w, mpz_ptr out,
                    mpz_srcptr a, mpz_srcptr b) {
    mpz_add(out, a, b);
    f2_reduce(w, out);
}

static void f2_difference(f2_arithmetic *w, mpz_ptr out,
                           mpz_srcptr a, mpz_srcptr b) {
    mpz_sub(out, a, b);
    f2_reduce(w, out);
}

static void f2_scale(f2_arithmetic *w, mpz_ptr out,
                       mpz_srcptr value, unsigned constant) {
    mpz_mul_ui(out, value, constant);
    f2_reduce(w, out);
}

static void f2_point_copy(f2_point *out, const f2_point *in) {
    for (unsigned i = 0; i < 4; ++i) mpz_set(out->v[i], in->v[i]);
    out->extended = in->extended;
    out->cached_ready = 0;
}

static void f2_point_commit(f2_point *out, mpz_t *values, unsigned extended) {
    for (unsigned i = 0; i < 3; ++i) mpz_set(out->v[i], values[i]);
    if (extended) mpz_set(out->v[3], values[3]);
    else mpz_set_ui(out->v[3], 0);
    out->extended = extended;
    out->cached_ready = 0;
}

/* Output temporaries 20..23 avoid aliasing a last-use input register. */
static void f2_finish_edwards(f2_arithmetic *w, f2_point *out,
                               mpz_srcptr e, mpz_srcptr f,
                               mpz_srcptr g, mpz_srcptr h,
                               unsigned extended) {
    mpz_t *s = w->scratch;
    if (w->direct) {
        /* The controller guards E,F,G,H before discarding X,T and G. */
        f2_sum(w, s[20], f, h);
        f2_difference(w, s[21], f, h);
        mpz_set_ui(s[22], 1);
        f2_point_commit(out, s + 20, 0);
        return;
    }
    f2_multiply(w, s[20], e, f);
    f2_multiply(w, s[21], g, h);
    f2_multiply(w, s[22], f, g);
    if (extended) f2_multiply(w, s[23], e, h);
    f2_point_commit(out, s + 20, extended);
}

static void f2_edwards_add(f2_arithmetic *w, f2_point *out,
                            const f2_point *left, f2_point *right,
                            unsigned negative, unsigned extended) {
    mpz_t *s = w->scratch;
    mpz_srcptr x = left->v[0], y = left->v[1], z = left->v[2];
    mpz_srcptr t = left->v[3], u = right->v[0], v = right->v[1];
    mpz_srcptr scale = right->v[2], q = right->v[3];
    if (!right->cached_ready || !w->cached_addends) {
        f2_sum(w, right->cached[0], u, v);
        f2_difference(w, right->cached[1], v, u);
        if (!w->coefficient_free)
            f2_multiply(w, right->cached[2], w->d, q);
        right->cached_ready = 1;
    }
    f2_multiply(w, s[0], x, u); /* XX */
    if (negative) { mpz_neg(s[0], s[0]); f2_reduce(w, s[0]); }
    f2_multiply(w, s[1], y, v); /* YY */
    mpz_srcptr addend_sum = right->cached[negative ? 1 : 0];
    if (w->coefficient_free) {
        /* EFD HWCD-2: general a, including its exceptional-law contract. */
        f2_multiply(w, s[2], z, q);
        if (negative) { mpz_neg(s[2], s[2]); f2_reduce(w, s[2]); }
        if (mpz_cmp_ui(scale, 1)) f2_multiply(w, s[3], t, scale);
        else mpz_set(s[3], t);
        f2_sum(w, s[4], s[3], s[2]); /* E */
        f2_difference(w, s[8], x, y);
        f2_multiply(w, s[5], s[8], addend_sum);
        f2_sum(w, s[5], s[5], s[1]);
        f2_difference(w, s[5], s[5], s[0]); /* F */
        f2_multiply(w, s[8], w->a, s[0]);
        f2_sum(w, s[6], s[1], s[8]); /* G */
        f2_difference(w, s[7], s[3], s[2]); /* H */
    } else {
        f2_multiply(w, s[2], t, right->cached[2]);
        if (negative) { mpz_neg(s[2], s[2]); f2_reduce(w, s[2]); }
        if (mpz_cmp_ui(scale, 1)) f2_multiply(w, s[3], z, scale);
        else mpz_set(s[3], z);
        f2_sum(w, s[8], x, y);
        f2_multiply(w, s[4], s[8], addend_sum);
        f2_difference(w, s[4], s[4], s[0]);
        f2_difference(w, s[4], s[4], s[1]); /* E */
        f2_difference(w, s[5], s[3], s[2]); /* F */
        f2_sum(w, s[6], s[3], s[2]); /* G */
        f2_multiply(w, s[8], w->a, s[0]);
        f2_difference(w, s[7], s[1], s[8]); /* H */
    }
    f2_finish_edwards(w, out, s[4], s[5], s[6], s[7], extended);
}

static void f2_edwards_double(f2_arithmetic *w, f2_point *out,
                               const f2_point *point, unsigned extended) {
    mpz_t *s = w->scratch;
    mpz_srcptr x = point->v[0], y = point->v[1], z = point->v[2];
    f2_multiply(w, s[0], x, x);
    f2_multiply(w, s[1], y, y);
    f2_multiply(w, s[2], z, z);
    f2_scale(w, s[2], s[2], 2);
    f2_multiply(w, s[3], w->a, s[0]);
    f2_sum(w, s[4], x, y);
    f2_multiply(w, s[4], s[4], s[4]);
    f2_difference(w, s[4], s[4], s[0]);
    f2_difference(w, s[4], s[4], s[1]);
    f2_sum(w, s[6], s[3], s[1]);
    f2_difference(w, s[5], s[6], s[2]);
    f2_difference(w, s[7], s[3], s[1]);
    f2_finish_edwards(w, out, s[4], s[5], s[6], s[7], extended);
}

static void f2_edwards_triple(f2_arithmetic *w, f2_point *out,
                               const f2_point *point, unsigned extended) {
    mpz_t *s = w->scratch;
    mpz_srcptr x = point->v[0], y = point->v[1], z = point->v[2];
    f2_multiply(w, s[0], y, y); /* YY */
    f2_multiply(w, s[1], x, x);
    f2_multiply(w, s[1], s[1], w->a); /* aXX */
    f2_sum(w, s[2], s[0], s[1]); /* Ap */
    f2_multiply(w, s[3], z, z);
    f2_scale(w, s[3], s[3], 2);
    f2_difference(w, s[3], s[3], s[2]);
    f2_scale(w, s[3], s[3], 2); /* B */
    f2_multiply(w, s[4], s[1], s[3]); /* xB */
    f2_multiply(w, s[5], s[0], s[3]); /* yB */
    f2_difference(w, s[6], s[0], s[1]);
    f2_multiply(w, s[6], s[2], s[6]); /* AA */
    f2_difference(w, s[7], s[6], s[5]); /* F */
    f2_sum(w, s[8], s[6], s[4]); /* G */
    f2_sum(w, s[9], s[5], s[6]);
    f2_multiply(w, s[9], x, s[9]); /* xE */
    f2_difference(w, s[10], s[4], s[6]);
    f2_multiply(w, s[10], y, s[10]); /* yH */
    f2_multiply(w, s[11], z, s[7]); /* zF */
    if (w->direct) {
        /* Native tripling maps (zF ± yH); its four factors survive in
         * 9..12 until the controller has accumulated every guard. */
        f2_multiply(w, s[12], z, s[8]);
        f2_sum(w, s[20], s[11], s[10]);
        f2_difference(w, s[21], s[11], s[10]);
        mpz_set_ui(s[22], 1);
        f2_point_commit(out, s + 20, 0);
        return;
    }
    if (extended) {
        f2_multiply(w, s[12], z, s[8]);
        f2_multiply(w, s[20], s[9], s[11]);
        f2_multiply(w, s[21], s[10], s[12]);
        f2_multiply(w, s[22], s[11], s[12]);
        f2_multiply(w, s[23], s[9], s[10]);
    } else {
        /* Cancel only the checked input Z; no unknown-field assumption. */
        f2_multiply(w, s[20], s[9], s[7]);
        f2_multiply(w, s[21], s[10], s[8]);
        f2_multiply(w, s[22], s[11], s[8]);
    }
    f2_point_commit(out, s + 20, extended);
}

static int f2_hessian_identity(f2_arithmetic *w, const f2_point *point) {
    if (mpz_sgn(point->v[0])) return 0;
    f2_sum(w, w->scratch[19], point->v[1], point->v[2]);
    return !mpz_sgn(w->scratch[19]);
}

static void f2_hessian_add(f2_arithmetic *w, f2_point *out,
                            const f2_point *left, f2_point *right,
                            unsigned negative) {
    mpz_t *s = w->scratch;
    if (f2_hessian_identity(w, left)) {
        /* A negative addend is represented by swapping its Y/Z coordinates. */
        if (!negative) { f2_point_copy(out, right); return; }
        mpz_set(s[20], right->v[0]);
        mpz_set(s[21], right->v[2]);
        mpz_set(s[22], right->v[1]);
        f2_point_commit(out, s + 20, 0);
        return;
    }
    if (f2_hessian_identity(w, right)) {
        f2_point_copy(out, left);
        return;
    }
    mpz_srcptr x = left->v[0], y = left->v[1], z = left->v[2];
    mpz_srcptr u = right->v[0], v = right->v[negative ? 2 : 1];
    mpz_srcptr q = right->v[negative ? 1 : 2];
    if (mpz_cmp_ui(q, 1)) {
        f2_multiply(w, s[0], x, q); f2_multiply(w, s[1], z, q);
    } else { mpz_set(s[0], x); mpz_set(s[1], z); }
    f2_multiply(w, s[2], y, u);
    f2_multiply(w, s[3], y, v);
    f2_multiply(w, s[4], z, v);
    if (!right->cached_ready || !w->cached_addends) {
        f2_multiply(w, right->cached[0], w->a, u);
        right->cached_ready = 1;
    }
    f2_multiply(w, s[5], x, right->cached[0]);
    if (!w->fast) {
        f2_multiply(w, s[20], s[0], s[1]);
        f2_multiply(w, s[6], s[2], s[3]);
        f2_difference(w, s[20], s[20], s[6]);
        f2_multiply(w, s[21], s[3], s[4]);
        f2_multiply(w, s[6], s[5], s[0]);
        f2_difference(w, s[21], s[21], s[6]);
        f2_multiply(w, s[22], s[5], s[2]);
        f2_multiply(w, s[6], s[1], s[4]);
        f2_difference(w, s[22], s[22], s[6]);
    } else {
        f2_sum(w, s[6], s[3], s[1]);
        f2_difference(w, s[7], s[0], s[2]);
        f2_multiply(w, s[8], s[6], s[7]); /* G */
        f2_difference(w, s[6], s[3], s[1]);
        f2_sum(w, s[7], s[0], s[2]);
        f2_multiply(w, s[9], s[6], s[7]); /* H */
        f2_sum(w, s[6], s[3], s[5]);
        f2_difference(w, s[7], s[0], s[4]);
        f2_multiply(w, s[10], s[6], s[7]); /* J */
        f2_difference(w, s[6], s[3], s[5]);
        f2_sum(w, s[7], s[0], s[4]);
        f2_multiply(w, s[11], s[6], s[7]); /* K */
        f2_difference(w, s[20], s[8], s[9]);
        f2_difference(w, s[21], s[11], s[10]);
        f2_sum(w, s[22], s[10], s[11]);
        f2_difference(w, s[22], s[22], s[8]);
        f2_difference(w, s[22], s[22], s[9]);
        f2_difference(w, s[6], s[1], s[5]);
        f2_sum(w, s[7], s[2], s[4]);
        f2_multiply(w, s[6], s[6], s[7]);
        f2_scale(w, s[6], s[6], 2);
        f2_difference(w, s[22], s[22], s[6]);
    }
    f2_point_commit(out, s + 20, 0);
}

static void f2_hessian_double(f2_arithmetic *w, f2_point *out,
                               const f2_point *point) {
    mpz_t *s = w->scratch;
    mpz_srcptr x = point->v[0], y = point->v[1], z = point->v[2];
    if (!w->fast) {
        f2_multiply(w, s[0], x, x);
        f2_multiply(w, s[0], s[0], x);
        f2_multiply(w, s[0], s[0], w->a);
        f2_multiply(w, s[1], y, y);
        f2_multiply(w, s[1], s[1], y);
        f2_multiply(w, s[2], z, z);
        f2_multiply(w, s[2], s[2], z);
        f2_difference(w, s[3], s[1], s[2]);
        f2_multiply(w, s[20], x, s[3]);
        f2_difference(w, s[3], s[0], s[1]);
        f2_multiply(w, s[21], z, s[3]);
        f2_difference(w, s[3], s[2], s[0]);
        f2_multiply(w, s[22], y, s[3]);
    } else {
        f2_sum(w, s[0], y, z); /* r */
        f2_difference(w, s[1], y, z); /* s */
        f2_multiply(w, s[2], s[0], s[0]); /* t */
        f2_multiply(w, s[3], s[1], s[1]); /* u */
        f2_scale(w, s[4], s[3], 3);
        f2_sum(w, s[4], s[2], s[4]); /* v */
        f2_scale(w, s[5], s[2], 3);
        f2_sum(w, s[5], s[5], s[3]); /* w */
        f2_multiply(w, s[6], s[0], s[4]); /* c */
        f2_multiply(w, s[7], s[1], s[5]); /* dd */
        f2_difference(w, s[8], s[5], s[4]);
        f2_multiply(w, s[8], s[8], x);
        f2_multiply(w, s[8], s[8], w->d);
        f2_scale(w, s[9], s[6], 3);
        f2_difference(w, s[9], s[9], s[8]); /* e */
        f2_multiply(w, s[20], x, s[7]);
        f2_scale(w, s[20], s[20], 2);
        mpz_neg(s[20], s[20]); f2_reduce(w, s[20]);
        f2_sum(w, s[10], s[7], s[9]);
        f2_multiply(w, s[21], s[10], z);
        f2_difference(w, s[10], s[7], s[9]);
        f2_multiply(w, s[22], s[10], y);
    }
    f2_point_commit(out, s + 20, 0);
}

static void f2_hessian_triple(f2_arithmetic *w, f2_point *out,
                               const f2_point *point) {
    mpz_t *s = w->scratch;
    mpz_srcptr x = point->v[0], y = point->v[1], z = point->v[2];
    f2_multiply(w, s[0], x, x);
    f2_multiply(w, s[0], s[0], x);
    f2_multiply(w, s[0], s[0], w->a); /* u */
    f2_multiply(w, s[1], y, y);
    f2_multiply(w, s[1], s[1], y); /* v */
    f2_multiply(w, s[2], z, z);
    f2_multiply(w, s[2], s[2], z); /* w */
    f2_difference(w, s[3], s[0], s[1]);
    f2_multiply(w, s[3], s[3], s[3]); /* aa */
    f2_difference(w, s[4], s[0], s[2]);
    f2_multiply(w, s[4], s[4], s[4]); /* bb */
    f2_difference(w, s[5], s[1], s[2]);
    f2_multiply(w, s[5], s[5], s[5]); /* cc */
    f2_sum(w, s[6], s[3], s[5]); /* dd */
    f2_sum(w, s[7], s[3], s[4]); /* e */
    f2_sum(w, s[8], s[0], s[1]);
    f2_sum(w, s[8], s[8], s[2]);
    f2_sum(w, s[9], s[4], s[6]);
    f2_multiply(w, s[20], s[8], s[9]);
    f2_multiply(w, s[20], s[20], w->inverse_d);
    f2_multiply(w, s[21], s[0], s[5]);
    f2_scale(w, s[21], s[21], 2);
    f2_difference(w, s[8], s[5], s[7]);
    f2_multiply(w, s[8], s[1], s[8]);
    f2_difference(w, s[21], s[21], s[8]);
    f2_multiply(w, s[22], s[1], s[4]);
    f2_scale(w, s[22], s[22], 2);
    f2_difference(w, s[8], s[4], s[6]);
    f2_multiply(w, s[8], s[0], s[8]);
    f2_difference(w, s[22], s[22], s[8]);
    f2_point_commit(out, s + 20, 0);
}

/* Membership is independent of affine-chart and component-factor checks. */
static int f2_membership(f2_arithmetic *w, const f2_point *point) {
    mpz_t *s = w->scratch;
    unsigned fields = w->model == 0 && point->extended ? 4 : 3;
    unsigned nonzero = 0;
    for (unsigned i = 0; i < fields; ++i) nonzero |= !!mpz_sgn(point->v[i]);
    if (!nonzero) return -1;
    mpz_srcptr x = point->v[0], y = point->v[1], z = point->v[2];
    f2_multiply(w, s[0], x, x);
    f2_multiply(w, s[1], y, y);
    f2_multiply(w, s[2], z, z);
    f2_multiply(w, s[0], s[0], w->a);
    if (w->model == 0) {
        if (point->extended) {
            f2_multiply(w, s[3], x, y);
            f2_multiply(w, s[4], z, point->v[3]);
            if (mpz_cmp(s[3], s[4])) return -1;
            f2_sum(w, s[3], s[0], s[1]);
            f2_difference(w, s[3], s[3], s[2]);
            f2_multiply(w, s[4], point->v[3], point->v[3]);
            f2_multiply(w, s[4], s[4], w->d);
            f2_difference(w, s[3], s[3], s[4]);
        } else {
            f2_sum(w, s[3], s[0], s[1]);
            f2_multiply(w, s[3], s[3], s[2]);
            f2_multiply(w, s[4], s[2], s[2]);
            f2_difference(w, s[3], s[3], s[4]);
            f2_multiply(w, s[4], x, x);
            f2_multiply(w, s[4], s[4], s[1]);
            f2_multiply(w, s[4], s[4], w->d);
            f2_difference(w, s[3], s[3], s[4]);
        }
    } else {
        f2_multiply(w, s[0], s[0], x);
        f2_multiply(w, s[1], s[1], y);
        f2_multiply(w, s[2], s[2], z);
        f2_sum(w, s[3], s[0], s[1]);
        f2_sum(w, s[3], s[3], s[2]);
        f2_multiply(w, s[4], x, y);
        f2_multiply(w, s[4], s[4], z);
        f2_multiply(w, s[4], s[4], w->d);
        f2_difference(w, s[3], s[3], s[4]);
    }
    return mpz_sgn(s[3]) ? -1 : 0;
}

/* Proper coordinate factors precede a global chart failure, as in Python.
 * Return 0=valid, 1=proper factor, 2=exceptional chart, -1=bad membership.
 */
static int f2_point_check(f2_arithmetic *w, const f2_point *point,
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
    return f2_membership(w, point);
}

/* Status: 0 empty, 1 running, 2 checked point, 3 proper factor,
 * 4 exceptional chart (caller must replay), 5 cancelled, 6 bad membership,
 * 8 checked fused Edwards XZ output (fields 0,1 only).
 * A context borrows both its ordinary arithmetic owner and registered program.
 * The adapter destroys this context before either borrowed object.
 */
typedef struct f2_scheduled_state f2_scheduled_state;
typedef struct f2_auxiliary_state f2_auxiliary_state;
typedef struct f2_construction_state f2_construction_state;
typedef struct f2_differential_state f2_differential_state;
typedef struct f2_kummer_state f2_kummer_state;
typedef struct f2_models_state f2_models_state;
typedef struct f2_recovery_state f2_recovery_state;
typedef struct f2_checks_state f2_checks_state;
typedef struct f2_pairs_state f2_pairs_state;
typedef struct f2_sequence_state f2_sequence_state;
static void f2_sequence_free(b4_f2_context *context);
static void f2_sequence_abort(b4_f2_context *context);
static int f2_sequence_active(const b4_f2_context *context);
static int f2_sequence_action(b4_f2_context *context);
static size_t f2_sequence_position(const b4_f2_context *context);
static void f2_pairs_free(b4_f2_context *context);
static void f2_pairs_abort(b4_f2_context *context);
static int f2_pairs_active(const b4_f2_context *context);
static int f2_pairs_action(b4_f2_context *context);
static void f2_scheduled_free(b4_f2_context *context);
static void f2_scheduled_abort(b4_f2_context *context);
static int f2_scheduled_active(const b4_f2_context *context);
static int f2_scheduled_action(b4_f2_context *context);
static void f2_auxiliary_free(b4_f2_context *context);
static void f2_auxiliary_abort(b4_f2_context *context);
static int f2_auxiliary_active(const b4_f2_context *context);
static int f2_auxiliary_action(b4_f2_context *context);
static void f2_construction_free(b4_f2_context *context);
static void f2_construction_abort(b4_f2_context *context);
static int f2_construction_active(const b4_f2_context *context);
static int f2_construction_action(b4_f2_context *context);
static void f2_differential_free(b4_f2_context *context);
static void f2_differential_abort(b4_f2_context *context);
static int f2_differential_active(const b4_f2_context *context);
static int f2_differential_action(b4_f2_context *context);
static void f2_kummer_free(b4_f2_context *context);
static void f2_kummer_abort(b4_f2_context *context);
static int f2_kummer_active(const b4_f2_context *context);
static int f2_kummer_action(b4_f2_context *context);
static void f2_models_free(b4_f2_context *context);
static void f2_models_abort(b4_f2_context *context);
static int f2_models_active(const b4_f2_context *context);
static int f2_models_action(b4_f2_context *context);
static void f2_recovery_free(b4_f2_context *context);
static void f2_recovery_abort(b4_f2_context *context);
static int f2_recovery_active(const b4_f2_context *context);
static int f2_recovery_action(b4_f2_context *context);
static void f2_checks_free(b4_f2_context *context);

struct b4_f2_context {
    f2_arithmetic math;
    f2_point *points, temporary;
    unsigned capacity, flags, normalized, guard_count, cancel_after, mapped;
    mpz_t guards[F2_GUARDS], product, factor, prefixes[64], reciprocal;
    b4_f2_program *program;
    f2_scheduled_state *scheduled;
    f2_auxiliary_state *auxiliary;
    f2_construction_state *construction;
    f2_differential_state *differential;
    f2_kummer_state *kummer;
    f2_models_state *models;
    f2_recovery_state *recovery;
    f2_checks_state *checks;
    f2_pairs_state *pairs;
    f2_sequence_state *sequence;
    unsigned construction_cancel_phase;
    b4_f2_info info;
    atomic_uint cancel;
};

static void f2_point_init(f2_point *point) {
    for (unsigned i = 0; i < 4; ++i) mpz_init(point->v[i]);
    for (unsigned i = 0; i < 4; ++i) mpz_init(point->cached[i]);
    point->extended = point->cached_ready = 0;
}

static void f2_point_clear(f2_point *point) {
    for (unsigned i = 0; i < 4; ++i) mpz_clear(point->v[i]);
    for (unsigned i = 0; i < 4; ++i) mpz_clear(point->cached[i]);
}

static int f2_points_reserve(b4_f2_context *context, unsigned count) {
    if (count <= context->capacity) return 0;
    f2_point *points = calloc(count, sizeof(*points));
    if (!points) return -2;
    for (unsigned i = 0; i < count; ++i) f2_point_init(points + i);
    for (unsigned i = 0; i < context->capacity; ++i)
        f2_point_clear(context->points + i);
    free(context->points);
    context->points = points;
    context->capacity = count;
    return 0;
}

b4_f2_context *b4_f2_create(b4_context *arithmetic) {
    if (!arithmetic || b4_ready(arithmetic)) return NULL;
    b4_f2_context *context = calloc(1, sizeof(*context));
    if (!context) return NULL;
    context->math.arithmetic = arithmetic;
    mpz_inits(context->math.a, context->math.d, context->math.inverse_d,
              context->math.inverse_modulus, context->math.inverse_parameter,
              context->math.proved_inverse,
              context->product, context->factor, context->reciprocal, NULL);
    for (unsigned i = 0; i < 24; ++i) mpz_init(context->math.scratch[i]);
    for (unsigned i = 0; i < F2_GUARDS; ++i) mpz_init(context->guards[i]);
    for (unsigned i = 0; i < 64; ++i) mpz_init(context->prefixes[i]);
    f2_point_init(&context->temporary);
    atomic_init(&context->cancel, 0);
    return context;
}

void b4_f2_destroy(b4_f2_context *context) {
    if (!context) return;
    f2_sequence_free(context);
    f2_pairs_free(context);
    f2_checks_free(context);
    f2_recovery_free(context);
    f2_models_free(context);
    f2_kummer_free(context);
    f2_differential_free(context);
    f2_construction_free(context);
    f2_auxiliary_free(context);
    f2_scheduled_free(context);
    if (context->program) atomic_fetch_sub(&context->program->borrowers, 1);
    for (unsigned i = 0; i < context->capacity; ++i)
        f2_point_clear(context->points + i);
    free(context->points);
    f2_point_clear(&context->temporary);
    for (unsigned i = 0; i < 24; ++i) mpz_clear(context->math.scratch[i]);
    for (unsigned i = 0; i < F2_GUARDS; ++i) mpz_clear(context->guards[i]);
    for (unsigned i = 0; i < 64; ++i) mpz_clear(context->prefixes[i]);
    mpz_clears(context->math.a, context->math.d, context->math.inverse_d,
               context->math.inverse_modulus, context->math.inverse_parameter,
               context->math.proved_inverse,
               context->product, context->factor, context->reciprocal, NULL);
    free(context);
}

static int f2_check(b4_f2_context *context, const f2_point *point) {
    context->info.work += 16;
    int status = f2_point_check(&context->math, point, context->factor);
    if (status) context->info.status = status == 1 ? 3 : status == 2 ? 4 : 6;
    return status;
}

static int f2_guard_flush(b4_f2_context *context) {
    unsigned count = context->guard_count;
    if (!count) return 0;
    mpz_set_ui(context->product, 1);
    for (unsigned i = 0; i < count; ++i)
        f2_multiply(&context->math, context->product,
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

static int f2_guard_add(b4_f2_context *context, mpz_srcptr value) {
    mpz_set(context->guards[context->guard_count++], value);
    /* Charge retained components immediately, including interrupted calls. */
    ++context->info.work;
    return context->guard_count == F2_GUARDS ? f2_guard_flush(context) : 0;
}

static int f2_accept(b4_f2_context *context, const f2_point *point) {
    if (!(context->flags & F2_POOLED)) return f2_check(context, point);
    unsigned count = !context->math.model && point->extended ? 4 : 3;
    for (unsigned i = 0; i < count; ++i)
        if (f2_guard_add(context, point->v[i])) return 1;
    return 0;
}

static int f2_unit(b4_f2_context *context, mpz_srcptr value) {
    mpz_ptr divisor = context->math.scratch[18];
    mpz_srcptr n = context->math.arithmetic->n;
    ++context->info.work;
    mpz_gcd(divisor, value, n);
    if (!mpz_cmp_ui(divisor, 1)) return 0;
    context->info.status = mpz_cmp(divisor, n) ? 3 : 4;
    if (context->info.status == 3) mpz_set(context->factor, divisor);
    return 1;
}

static int f2_normalize(b4_f2_context *context,
                         const unsigned short *slots, size_t count,
                         unsigned inverse_first) {
    f2_arithmetic *w = &context->math;
    mpz_srcptr n = w->arithmetic->n;
    unsigned saturated = 0;
    for (size_t i = 0; i < count; ++i) {
        if (f2_unit(context, context->points[slots[i]].v[2])) {
            if (context->info.status == 3) return 1;
            saturated = 1;
        }
    }
    if (saturated) return 1;
    context->info.status = 1;
    mpz_set_ui(context->product, 1);
    for (size_t i = 0; i < count; ++i) {
        mpz_set(context->prefixes[i], context->product);
        f2_multiply(w, context->product, context->product,
                     context->points[slots[i]].v[2]);
    }
    context->info.work += mpz_sizeinbase(n, 2) + 7 * count;
    if (!inverse_first && f2_unit(context, context->product)) return 1;
    if (!mpz_invert(context->reciprocal, context->product, n)) {
        context->info.status = 6; /* The unit proof above must suffice. */
        return 1;
    }
    for (size_t i = count; i-- > 0;) {
        f2_point *point = context->points + slots[i];
        f2_multiply(w, w->scratch[17], context->reciprocal,
                     context->prefixes[i]);
        f2_multiply(w, context->reciprocal, context->reciprocal, point->v[2]);
        unsigned fields = !w->model && point->extended ? 4 : 3;
        for (unsigned j = 0; j < fields; ++j)
            f2_multiply(w, point->v[j], point->v[j], w->scratch[17]);
        point->cached_ready = 0;
    }
    return 0;
}

/* Other curve-package tasks share inverse_d scratch. The proof cache
 * therefore owns a separate value and binds both the actual modulus and
 * centered parameter. */
static int f2_hessian_inverse(b4_f2_context *context) {
    f2_arithmetic *w = &context->math;
    mpz_srcptr n = w->arithmetic->n;
    if (w->inverse_ready && !mpz_cmp(w->inverse_modulus, n) &&
        !mpz_cmp(w->inverse_parameter, w->d)) {
        mpz_set(w->inverse_d, w->proved_inverse);
        return 0;
    }
    if (f2_unit(context, w->d)) return 1;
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

static int f2_full_input(b4_f2_context *context) {
    f2_arithmetic *w = &context->math;
    f2_point *base = context->points;
    if (f2_membership(w, base)) {
        context->info.status = 0;
        return -1;
    }
    unsigned fields = w->model ? 3 : 4;
    for (unsigned i = 0; i < fields; ++i)
        if (f2_guard_add(context, base->v[i])) return 0;
    if (context->flags & F2_AFFINE) {
        unsigned short slot = 0;
        if (f2_normalize(context, &slot, 1, 1)) return 0;
    }
    if (w->model) f2_hessian_inverse(context);
    return 0;
}

int b4_f2_begin(b4_f2_context *context, b4_f2_program *program,
                 b4_value n, b4_value a, b4_value d,
                 const b4_value *point, unsigned flags) {
    if (!context || !program || !point || context->info.status == 1 ||
        flags & ~127u || (program->model && (flags & F2_FINAL)) ||
        !!(flags & F2_FAST) != program->native_tripling ||
        !canonical(n, 128) || !canonical(a, 128) || !canonical(d, 128) ||
        b4_ready(context->math.arithmetic)) return -1;
    unsigned fields = program->model ? 3 : 4;
    for (unsigned i = 0; i < fields; ++i)
        if (!canonical(point[i], 128)) return -1;
    if (f2_points_reserve(context, program->slots)) return -2;
    f2_sequence_abort(context);
    f2_pairs_abort(context);
    f2_recovery_abort(context);
    f2_models_abort(context);
    f2_kummer_abort(context);
    f2_differential_abort(context);
    f2_construction_abort(context);
    f2_auxiliary_abort(context);
    f2_scheduled_abort(context);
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
    f2_arithmetic *w = &context->math;
    import_value(w->arithmetic->n, n);
    mpz_srcptr modulus = w->arithmetic->n;
    if (mpz_cmp_ui(modulus, 3) < 0 || !mpz_odd_p(modulus)) {
        context->info.status = 0; return -1;
    }
    import_value(w->a, a); import_value(w->d, d);
    if (mpz_cmp(w->a, modulus) >= 0 || mpz_cmp(w->d, modulus) >= 0) {
        context->info.status = 0; return -1;
    }
    w->model = program->model; w->fast = !!(flags & F2_FAST);
    w->coefficient_free = !!(flags & F2_COEFFICIENT_FREE);
    w->cached_addends = !!(flags & F2_CACHED);
    w->direct = 0;
    f2_point *base = context->points;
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
    return f2_full_input(context);
}

static int f2_full_action(b4_f2_context *context) {
    b4_f2_program *program = context->program;
    if (!context->normalized && (context->flags & F2_NORMALIZE) &&
        context->info.position == program->normalize_at &&
        context->info.position < context->info.instructions) {
        context->normalized = 1;
        if (f2_guard_flush(context) ||
            (program->normalize_count &&
             f2_normalize(context, program->normalize,
                            program->normalize_count, 1)))
            return 1;
    }
    if (context->info.position == context->info.instructions) {
        f2_point *output = context->points + program->output;
        if (f2_guard_flush(context)) return 1;
        if (!context->mapped && f2_check(context, output)) return 1;
        if (context->flags & F2_FINAL) {
            if (!context->mapped) {
                /* Scalar-one or an output that precedes the last action
                 * retains the checked full-point map rather than fusing. */
                f2_sum(&context->math, context->math.scratch[20],
                         output->v[2], output->v[1]);
                f2_difference(&context->math, context->math.scratch[21],
                                output->v[2], output->v[1]);
                mpz_set(output->v[0], context->math.scratch[20]);
                mpz_set(output->v[1], context->math.scratch[21]);
                context->mapped = 1;
            }
            unsigned saturated = 0;
            for (unsigned i = 0; i < 2; ++i) {
                if (f2_unit(context, output->v[i])) {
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
    unsigned dest = f2_u16(code), left = f2_u16(code + 2);
    unsigned right = f2_u16(code + 4), op = code[6], extended = code[7];
    f2_arithmetic *w = &context->math;
    f2_point *out = context->points + dest, *input = context->points + left;
    f2_point *addend = context->points + right;
    w->direct = !!(context->flags & F2_FINAL) &&
                context->info.position + 1 == context->info.instructions &&
                dest == program->output;
    context->info.work += 32;
    if (op == 2) {
        if (w->model) f2_hessian_double(w, out, input);
        else f2_edwards_double(w, out, input, extended);
        ++context->info.doubles;
    } else if (op == 3) {
        if (w->fast) {
            if (w->model) f2_hessian_triple(w, out, input);
            else f2_edwards_triple(w, out, input, extended);
        } else {
            f2_point *twice = &context->temporary;
            unsigned direct = w->direct;
            w->direct = 0;
            if (w->model) f2_hessian_double(w, twice, input);
            else f2_edwards_double(w, twice, input, 1);
            if (f2_accept(context, twice)) return 1;
            w->direct = direct;
            if (w->model) f2_hessian_add(w, out, twice, input, 0);
            else f2_edwards_add(w, out, twice, input, 0, extended);
        }
        ++context->info.triples;
    } else {
        if (w->model) f2_hessian_add(w, out, input, addend, op == 5);
        else f2_edwards_add(w, out, input, addend, op == 5, extended);
        ++context->info.additions;
    }
    ++context->info.position;
    if (w->direct) {
        context->mapped = 1;
        unsigned first = op == 3 && w->fast ? 9 : 4;
        for (unsigned i = first; i < first + 4; ++i)
            if (f2_guard_add(context, w->scratch[i])) return 1;
        return 0;
    }
    return f2_accept(context, out);
}

int b4_f2_step(b4_f2_context *context, unsigned milliseconds,
                unsigned actions) {
    if (!context || (!context->program && !f2_scheduled_active(context) &&
                     !f2_auxiliary_active(context) &&
                     !f2_construction_active(context) &&
                     !f2_differential_active(context) &&
                     !f2_kummer_active(context) &&
                     !f2_models_active(context) &&
                     !f2_recovery_active(context) &&
                     !f2_pairs_active(context)) ||
        !milliseconds || milliseconds > 5 ||
        !actions || actions > b4_slice_actions()) return -1;
    if (context->info.status != 1)
        return context->info.status == 5 ? -3 : context->info.status >= 2 ? 1 : -1;
    ++context->info.calls;
    uint64_t now = nanoseconds(NULL, CLOCK_MONOTONIC);
    if (!now) return -1;
    uint64_t end = now + (uint64_t)milliseconds * 1000000u;
    for (unsigned i = 0; i < actions; ++i) {
        if (atomic_load(&context->cancel) ||
            (context->cancel_after &&
             f2_sequence_position(context) >= context->cancel_after)) {
            context->info.status = 5;
            return -3;
        }
        int complete = f2_sequence_active(context) ? f2_sequence_action(context) :
                       f2_pairs_active(context) ? f2_pairs_action(context) :
                       f2_recovery_active(context) ? f2_recovery_action(context) :
                       f2_models_active(context) ? f2_models_action(context) :
                       f2_kummer_active(context) ? f2_kummer_action(context) :
                       f2_differential_active(context) ? f2_differential_action(context) :
                       f2_construction_active(context) ? f2_construction_action(context) :
                       f2_auxiliary_active(context) ? f2_auxiliary_action(context) :
                       f2_scheduled_active(context) ? f2_scheduled_action(context) :
                                                     f2_full_action(context);
        if (complete) return 1;
        now = nanoseconds(NULL, CLOCK_MONOTONIC);
        if (!now) return -1;
        if (now >= end) break;
    }
    return 0;
}

int b4_f2_info_get(const b4_f2_context *context, b4_f2_info *info) {
    if (!context || !info) return -1;
    *info = context->info;
    return 0;
}

int b4_f2_get(const b4_f2_context *context, unsigned field, b4_atom *out) {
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

void b4_f2_cancel(b4_f2_context *context) {
    if (context) atomic_store(&context->cancel, 1);
}

void b4_f2_abort(b4_f2_context *context) {
    if (!context) return;
    f2_sequence_abort(context);
    f2_pairs_abort(context);
    f2_recovery_abort(context);
    f2_models_abort(context);
    f2_kummer_abort(context);
    f2_differential_abort(context);
    f2_construction_abort(context);
    f2_auxiliary_abort(context);
    f2_scheduled_abort(context);
    if (context->program) atomic_fetch_sub(&context->program->borrowers, 1);
    context->program = NULL;
    memset(&context->info, 0, sizeof(context->info));
    context->guard_count = 0;
}

int b4_f2_faults(b4_f2_context *context, unsigned cancel_after_actions) {
    if (!context || cancel_after_actions > 3u * 512001u + 128u) return -1;
    context->cancel_after = cancel_after_actions;
    return 0;
}

#include "f2_scheduled.c"
#include "f2_auxiliary.c"
#include "f2_construction.c"
#include "f2_differential.c"
#include "f2_kummer.c"
#include "f2_models.c"
#include "f2_recovery.c"
#include "f2_continuation.c"
#include "f2_checks.c"
#include "f2_pairs.c"
#include "f2_sequence.c"
