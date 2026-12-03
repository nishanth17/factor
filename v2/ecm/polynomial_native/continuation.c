#include "internal.h"
#include <stdlib.h>

static unsigned gcd_small(unsigned a, unsigned b)
{
    unsigned t;
    while (b) { t = a % b; a = b; b = t; }
    return a;
}

static size_t wheel_degree(unsigned wheel)
{
    unsigned remaining = wheel, totient = wheel;
    for (unsigned prime = 2; prime <= remaining / prime; ++prime) {
        if (remaining % prime) continue;
        totient -= totient / prime;
        do {
            remaining /= prime;
        } while (remaining % prime == 0);
    }
    if (remaining > 1) totient -= totient / remaining;

    /* Negation pairs coprime offsets on the two sides of an even wheel. */
    return totient / 2;
}

static int prepare_baby_offsets(polynomial_context *c, unsigned wheel, size_t block)
{
    size_t degree = c->baby_wheel == wheel ? c->baby_degree : wheel_degree(wheel);
    size_t candidates = wheel / 2 - 1;
    /* A continuation reports the same logical wheel work for each curve,
     * independent of how curves are distributed across retained owners. */
    c->counts[C_WORK] += candidates;
    if (degree > 8192 || block > degree) return c->error = POLYNOMIAL_INVALID;
    if (c->baby_wheel != wheel) {
        if (degree > c->baby_capacity) {
            unsigned *babies = polynomial_allocate(c, degree, sizeof(*babies));
            if (!babies) return c->error;
            free(c->babies);
            c->babies = babies;
            c->baby_capacity = degree;
        }

        size_t index = 0;
        for (unsigned offset = 1; offset < wheel / 2; offset += 2) {
            if (gcd_small(offset, wheel) == 1) c->babies[index++] = offset;
        }
        /* The offsets depend only on the wheel, so they also survive a failed
         * curve import. The active continuation keeps its own geometry. */
        c->baby_wheel = wheel;
        c->baby_degree = degree;
    }
    c->counts[C_WORK] += candidates;
    return POLYNOMIAL_OK;
}

static void put_point(polynomial_poly *points, size_t index, const polynomial_poly *point)
{
    mpz_set(points->v[2 * index], point->v[0]);
    mpz_set(points->v[2 * index + 1], point->v[1]);
}

int polynomial_begin(polynomial_context *c, const unsigned char *x,
                const unsigned char *z, const unsigned char *a24,
                uint32_t b1, uint32_t b2, uint32_t wheel, uint32_t block)
{
    return polynomial_begin_extended(c, x, z, a24, b1, b2, wheel, block, 1);
}

static int begin_curve(polynomial_context *c, const unsigned char *x,
                       const unsigned char *z, const unsigned char *coefficient,
                       const unsigned char *beta, uint32_t b1, uint32_t b2,
                       uint32_t wheel, uint32_t block, unsigned extension)
{
    size_t mark;
    polynomial_poly *value;
    if (!c || !x || !z || !coefficient || mpz_even_p(c->n) || mpz_cmp_ui(c->n, 3) < 0 ||
        wheel < 6 || wheel > b1 || wheel > 100000 || (wheel & 1) ||
        b1 > 2000000 || b1 >= b2 || b2 > 1000000000 || !block || block > 8192) return POLYNOMIAL_INVALID;
    if (extension != 1 &&
        ((extension != 3 && extension != POLYNOMIAL_SQUARE_13) ||
         wheel % 210 || c->options.giant_reuse)) return POLYNOMIAL_INVALID;
    if (extension == POLYNOMIAL_SQUARE_13 && wheel % POLYNOMIAL_SQUARE_STRIDE == 0) return POLYNOMIAL_INVALID;
    if (atomic_exchange(&c->busy, 1)) return POLYNOMIAL_BUSY;
    c->extension = extension;
    c->error = 0; c->begun = c->ready = c->terminal = 0;
    c->event = 0; c->event_a = c->event_b = 0;
    c->scratch.used = c->buffers_used = 0;
    mark = c->scratch.used;
    if (polynomial_check(c) || prepare_baby_offsets(c, wheel, block)) goto done;
    size_t degree = c->baby_degree;
    if (!(value = polynomial_temp(c, 1)) || polynomial_resize(c, &c->point, 2) ||
        polynomial_import(c, value, x, 1)) goto done;
    mpz_set(c->point.v[0], value->v[0]);
    if (polynomial_import(c, value, z, 1)) goto done;
    mpz_set(c->point.v[1], value->v[0]);
    if (!mpz_sgn(c->point.v[0]) && !mpz_sgn(c->point.v[1])) { c->error = POLYNOMIAL_INVALID; goto done; }
    if (polynomial_import(c, &c->curve_coefficients, coefficient, 1)) goto done;
    /* The vector length distinguishes (a24) from (alpha, beta). Importing
     * a single coefficient resets the chart when the owner is reused. */
    if (beta) {
        if (polynomial_import(c, value, beta, 1) ||
            polynomial_resize(c, &c->curve_coefficients, 2)) goto done;
        mpz_set(c->curve_coefficients.v[1], value->v[0]);
    }
    if (polynomial_resize(c, &c->h, degree) ||
        polynomial_resize(c, &c->giant_cursor, 6)) goto done;
    c->h.length = 1; mpz_set_ui(c->h.v[0], 1);
    c->giant_cursor.length = 0;
    mpz_set_ui(c->factor, 0);
    c->b1 = b1; c->b2 = b2; c->wheel = wheel; c->block = block;
    c->degree = degree;
    if (extension == POLYNOMIAL_SQUARE_13) {
        /* A prime beyond B1 is coprime to both strides. Write it as
         * k*wheel +/- baby with a positive baby less than 13*wheel.
         * Squaring permits a negative k to be reflected, and k cannot
         * be zero or a multiple of 13. Include the full margin at each end. */
        uint32_t margin = wheel * POLYNOMIAL_SQUARE_STRIDE;
        c->first = b1 + 1 > margin ? (b1 + wheel - margin) / wheel : 1;
        c->last = (b2 + margin) / wheel;
    } else {
        c->first = (b1 + 1 + wheel / 2) / wheel;
        c->last = (b2 + wheel / 2) / wheel;
    }
    c->next = c->first;
    c->begun = 1;
done:
    c->scratch.used = mark;
    atomic_store(&c->busy, 0);
    return c->error;
}

int polynomial_begin_extended(polynomial_context *c, const unsigned char *x,
                      const unsigned char *z, const unsigned char *a24,
                      uint32_t b1, uint32_t b2, uint32_t wheel, uint32_t block,
                      unsigned extension)
{
    if (extension != 1 && extension != 3) return POLYNOMIAL_INVALID;
    return begin_curve(c, x, z, a24, NULL, b1, b2, wheel, block, extension);
}

int polynomial_begin_square13(polynomial_context *c, const unsigned char *x,
                     const unsigned char *z, const unsigned char *a24,
                     uint32_t b1, uint32_t b2, uint32_t wheel, uint32_t block)
{
    return begin_curve(c, x, z, a24, NULL, b1, b2, wheel, block, POLYNOMIAL_SQUARE_13);
}

int polynomial_begin_translated_cubic(polynomial_context *c, const unsigned char *x,
                              const unsigned char *z, const unsigned char *alpha,
                              const unsigned char *beta, uint32_t b1, uint32_t b2,
                              uint32_t wheel, uint32_t block)
{
    if (!beta) return POLYNOMIAL_INVALID;
    return begin_curve(c, x, z, alpha, beta, b1, b2, wheel, block, 3);
}

/* Build the baby divisor B(X) from all coprime wheel offsets. Its
 * reversed polynomial has constant term one, so the monic reduction
 * can use a reciprocal over the composite ring. */
static int prepare_tree(polynomial_context *c, polynomial_poly *reverse)
{
    if (polynomial_build_tree(c, &c->tree, &c->roots, !c->options.evaluation_block_size))
        return c->error;
    const polynomial_poly *root = polynomial_tree_root(c->tree);
    size_t width = root->length;
    size_t precision = c->degree + !c->options.tight_inverse;
    if (c->execution == POLYNOMIAL_RNS_SHORT_ROOT_PROJECTION_MODE && c->options.evaluation &&
        !c->options.evaluation_block_size) {
        size_t giants = c->last - c->first + 1;
        if (giants <= c->block && giants + 1 < c->degree) {
            /* One giant product below the baby degree needs no root
             * reduction. Reversing it to the baby degree would introduce
             * leading zeros, which leave only giants+1 reciprocal terms
             * in the requested low product. */
            precision = width = giants + 1;
        }
    }
    if (polynomial_slice(c, reverse, root, root->length - width, width, 1) ||
        polynomial_inverse(c, &c->inverse, reverse, precision))
        return c->error;
    c->ready = 1;
    return POLYNOMIAL_OK;
}

static int prepare_linear(polynomial_context *c)
{
    size_t mark = c->scratch.used, index, count = 0, output = 0, wanted = 0, i;
    polynomial_poly *value, *points, *roots, *step, *previous, *current, *following, *reverse;
    unsigned char selected[64];
    uint64_t labels[64];
    if (!(value = polynomial_temp(c, 2)) || !(points = polynomial_temp(c, 128)) ||
        !(roots = polynomial_temp(c, 1)) || !(step = polynomial_temp(c, 2)) ||
        !(previous = polynomial_temp(c, 2)) || !(current = polynomial_temp(c, 2)) ||
        !(following = polynomial_temp(c, 2)) || !(reverse = polynomial_temp(c, 1))) goto done;
    mpz_mul_ui(value->v[0], c->curve_coefficients.v[0], 4);
    mpz_sub_ui(value->v[0], value->v[0], 2);
    mpz_mod(value->v[0], value->v[0], c->n);
    mpz_mul(value->v[0], value->v[0], value->v[0]); mpz_sub_ui(value->v[0], value->v[0], 4);
    mpz_gcd(value->v[1], value->v[0], c->n); c->counts[C_GCD]++;
    if (mpz_cmp_ui(value->v[1], 1) > 0) {
        if (mpz_cmp(value->v[1], c->n)) polynomial_found(c, value->v[1], 1, 0, 0);
        else { c->event = 2; c->error = c->terminal = POLYNOMIAL_SATURATED; }
        goto done;
    }
    selected[0] = 0; labels[0] = UINT64_MAX;
    if (polynomial_normalize(c, roots, &c->point, selected, labels, 10) || polynomial_scalar(c, step, 2)) goto done;
    labels[0] = UINT64_MAX - 1;
    if (polynomial_normalize(c, roots, step, selected, labels, 10) ||
        polynomial_copy(c, previous, &c->point) || polynomial_scalar(c, current, 3) ||
        polynomial_resize(c, &c->roots, c->degree)) goto done;
    for (index = 1; index < c->wheel / 2; index += 2) {
        put_point(points, count, index == 1 ? &c->point : current);
        labels[count] = index;
        selected[count] = wanted < c->degree && c->babies[wanted] == index;
        if (selected[count]) wanted++;
        count++;
        if (count == 64 || index + 2 >= c->wheel / 2) {
            points->length = 2 * count;
            if (polynomial_normalize(c, roots, points, selected, labels, 10)) goto done;
            for (i = 0; i < roots->length; i++) mpz_set(c->roots.v[output++], roots->v[i]);
            count = 0; points->length = 128;
        }
        if (index >= 3 && index + 2 < c->wheel / 2) {
            if (polynomial_point_add(c, following, current, step, previous) ||
                polynomial_copy(c, previous, current) || polynomial_copy(c, current, following)) goto done;
        }
    }
    if (output != c->degree) {
        c->error = POLYNOMIAL_INVALID;
        goto done;
    }
    prepare_tree(c, reverse);
done:
    c->scratch.used = mark;
    return c->error;
}

static int prepare(polynomial_context *c)
{
    if (c->extension == 1) return prepare_linear(c);

    size_t mark = c->scratch.used;
    polynomial_poly *reverse = polynomial_temp(c, 1);
    if (reverse && !polynomial_cubic_roots(c, &c->roots, 0, 0)) prepare_tree(c, reverse);
    c->scratch.used = mark;
    return c->error;
}

static int giants(polynomial_context *c, polynomial_poly *out, polynomial_poly *cursor,
                    uint32_t start, uint32_t stop, int reuse)
{
    if (c->extension != 1) return polynomial_cubic_roots(c, out, start, stop);

    size_t mark = c->scratch.used, count = stop - start, offset = 1, i;
    uint32_t k;
    polynomial_poly *step, *current, *previous, *following, *points;
    unsigned char selected[8194];
    uint64_t labels[8194];
    if (!(step = polynomial_temp(c, 2)) || !(current = polynomial_temp(c, 2)) ||
        !(previous = polynomial_temp(c, 2)) || !(following = polynomial_temp(c, 2)) ||
        !(points = polynomial_temp(c, 2 * (count + 2)))) goto done;
    if (reuse && c->giant_cursor.length) {
        if (polynomial_slice(c, step, &c->giant_cursor, 0, 2, 0) ||
            polynomial_slice(c, previous, &c->giant_cursor, 2, 2, 0) ||
            polynomial_slice(c, current, &c->giant_cursor, 4, 2, 0)) goto done;
    } else if (polynomial_scalar(c, step, c->wheel) ||
        polynomial_scalar(c, current, (uint64_t)start * c->wheel) ||
        polynomial_scalar(c, previous, (uint64_t)(start - 1) * c->wheel)) goto done;
    put_point(points, 0, step); labels[0] = UINT64_MAX - 2; selected[0] = 0;
    if (start > 1) {
        put_point(points, 1, previous); labels[1] = (uint64_t)(start - 1) * c->wheel;
        selected[1] = 0; offset++;
    }
    for (k = start; k < stop; k++) {
        i = offset + k - start;
        put_point(points, i, current); labels[i] = (uint64_t)k * c->wheel; selected[i] = 1;
        if (reuse ? k < c->last : k + 1 < stop) {
            if (k == 1) polynomial_scalar(c, following, 2 * (uint64_t)c->wheel);
            else polynomial_point_add(c, following, current, step, previous);
            if (c->error || polynomial_copy(c, previous, current) || polynomial_copy(c, current, following)) goto done;
        }
    }
    points->length = 2 * (offset + count);
    if (polynomial_normalize(c, out, points, selected, labels, 10)) goto done;
    if (reuse) {
        if (polynomial_resize(c, cursor, 6)) goto done;
        put_point(cursor, 0, step); put_point(cursor, 1, previous); put_point(cursor, 2, current);
    }
done:
    c->scratch.used = mark;
    return c->error;
}

/* Multiply the next giant product into H modulo B. This retains a
 * polynomial of degree less than B while preserving its values at all
 * baby roots. A root collision modulo a factor makes such a value zero. */
static int block(polynomial_context *c)
{
    size_t mark = c->scratch.used, i;
    uint32_t stop = c->next + c->block;
    polynomial_poly *roots, *cursor, *reduced, *product, *updated;
    const polynomial_poly *baby, *root;
    if (stop > c->last + 1) stop = c->last + 1;
    if (!(roots = polynomial_temp(c, 1)) || !(cursor = polynomial_temp(c, 0)) ||
        !(reduced = polynomial_temp(c, 1)) || !(product = polynomial_temp(c, 1)) ||
        !(updated = polynomial_temp(c, 1))) goto done;
    if (giants(c, roots, cursor, c->next, stop, c->options.giant_reuse)) goto done;
    if (!roots->length) {
        /* A one-row quadratic block can contain an omitted giant only. */
        c->next = stop;
        c->counts[C_BLOCKS]++;
        goto done;
    }
    if (polynomial_build_tree(c, &c->working_tree, roots, 0)) goto done;
    root = polynomial_tree_root(c->working_tree); baby = polynomial_tree_root(c->tree);
    if (polynomial_remainder(c, reduced, root, baby, &c->inverse)) goto done;
    if (c->options.small_kernels && c->h.length == 1 && mpz_cmp_ui(c->h.v[0], 1) == 0) {
        if (polynomial_copy(c, updated, reduced)) goto done;
    } else if (polynomial_multiply(c, product, &c->h, reduced) ||
        polynomial_remainder(c, updated, product, baby, &c->inverse)) goto done;
    if (polynomial_check(c)) goto done;
    /* Capacities were retained at begin. Swaps perform no allocation, and
     * H, giant progress and the prospective cursor publish together. */
    for (i = 0; i < updated->length; i++) mpz_swap(c->h.v[i], updated->v[i]);
    c->h.length = updated->length;
    if (c->options.giant_reuse) {
        for (i = 0; i < 6; i++) mpz_swap(c->giant_cursor.v[i], cursor->v[i]);
        c->giant_cursor.length = 6;
    }
    c->next = stop;
    c->counts[C_BLOCKS]++;
done:
    c->scratch.used = mark;
    return c->error;
}

/* Multipoint evaluation followed by a product GCD tests the whole
 * rectangle. A saturated product needs finer GCDs and may require
 * replaying individual baby and giant pairs. */
static int finish_body(polynomial_context *c)
{
    size_t mark = c->scratch.used, i, j;
    uint32_t start, stop, k;
    polynomial_poly *values, *arithmetic, *roots, *cursor;
    unsigned char saturated[8192];
    if (!(values = polynomial_temp(c, 1)) || !(arithmetic = polynomial_temp(c, 2)) ||
        !(roots = polynomial_temp(c, 1)) || !(cursor = polynomial_temp(c, 0))) goto done;
    if (c->options.evaluation_block_size) polynomial_evaluate(c, values, &c->h, &c->roots);
    else polynomial_tree_evaluate(c, values, &c->h, c->tree, &c->inverse);
    if (c->error) goto done;
    mpz_set_ui(arithmetic->v[0], 1);
    for (i = 0; i < values->length; i++) {
        mpz_mul(arithmetic->v[0], arithmetic->v[0], values->v[i]);
        mpz_mod(arithmetic->v[0], arithmetic->v[0], c->n);
    }
    mpz_gcd(arithmetic->v[1], arithmetic->v[0], c->n); c->counts[C_GCD]++;
    if (mpz_cmp_ui(arithmetic->v[1], 1) == 0) { c->terminal = POLYNOMIAL_COMPLETE; goto done; }
    if (mpz_cmp(arithmetic->v[1], c->n)) { polynomial_found(c, arithmetic->v[1], 20, 0, 0); goto done; }
    for (i = 0; i < values->length; i++) {
        if (polynomial_check(c)) goto done;
        c->counts[C_RECOVERY]++; c->counts[C_WORK]++;
        mpz_gcd(arithmetic->v[1], values->v[i], c->n); c->counts[C_GCD]++;
        if (mpz_cmp_ui(arithmetic->v[1], 1) > 0 && mpz_cmp(arithmetic->v[1], c->n) < 0) {
            uint32_t baby = c->extension == POLYNOMIAL_SQUARE_13 ?
                polynomial_square_baby(c->wheel, c->babies[i]) : c->babies[i];
            polynomial_found(c, arithmetic->v[1], 21, baby, 0); goto done;
        }
        saturated[i] = mpz_cmp(arithmetic->v[1], c->n) == 0;
    }
    for (start = c->first; start <= c->last; start = stop) {
        stop = start + c->block; if (stop > c->last + 1) stop = c->last + 1;
        if (giants(c, roots, cursor, start, stop, 0)) goto done;
        /* Replay the same compact root order as the product tree. */
        size_t giant = 0;
        for (k = start; k < stop; k++) {
            if (c->extension == POLYNOMIAL_SQUARE_13 && k % POLYNOMIAL_SQUARE_STRIDE == 0) continue;
            for (j = 0; j < c->degree; j++) if (saturated[j]) {
                if (polynomial_check(c)) goto done;
                c->counts[C_RECOVERY]++; c->counts[C_WORK]++;
                mpz_sub(arithmetic->v[0], c->roots.v[j], roots->v[giant]);
                mpz_gcd(arithmetic->v[1], arithmetic->v[0], c->n); c->counts[C_GCD]++;
                if (mpz_cmp_ui(arithmetic->v[1], 1) > 0 && mpz_cmp(arithmetic->v[1], c->n) < 0) {
                    uint32_t baby = c->extension == POLYNOMIAL_SQUARE_13 ?
                        polynomial_square_baby(c->wheel, c->babies[j]) : c->babies[j];
                    polynomial_found(c, arithmetic->v[1], 22, (uint64_t)k * c->wheel, baby);
                    goto done;
                }
            }
            ++giant;
        }
    }
    c->event = 23; c->terminal = c->error = POLYNOMIAL_SATURATED;
done:
    c->scratch.used = mark;
    return c->error;
}

int polynomial_advance(polynomial_context *c, unsigned blocks, unsigned complete)
{
    unsigned i;
    unsigned trace, final_trace;
    int status;
    if (!c || !c->begun || blocks > 64 || complete > 1) return POLYNOMIAL_INVALID;
    if (atomic_exchange(&c->busy, 1)) return POLYNOMIAL_BUSY;
    trace = c->observed ? polynomial_trace_enter(c, P_CONTROL) : 0;
    c->error = 0; c->scratch.used = c->buffers_used = 0;
    c->last_poll_ns = 0; c->poll_actions = 0;
    if (polynomial_check(c)) goto done;
    if (c->terminal) goto done;
    if (!c->ready && prepare(c)) goto done;
    for (i = 0; i < blocks && c->next <= c->last; i++) if (block(c)) goto done;
    if (complete && c->next > c->last) {
        final_trace = c->observed ? polynomial_trace_enter(c, P_FINALIZATION) : 0;
        finish_body(c);
        polynomial_trace_leave(c, final_trace);
    }
done:
    polynomial_trace_leave(c, trace);
    status = c->error ? c->error : c->terminal;
    c->scratch.used = c->buffers_used = 0;
    atomic_store(&c->busy, 0);
    return status;
}
