#include "internal.h"

int polynomial_found(polynomial_context *c, const mpz_t divisor,
               unsigned event, uint64_t a, uint64_t b)
{
    if (mpz_cmp_ui(divisor, 1) <= 0 || mpz_cmp(divisor, c->n) >= 0 ||
        !mpz_divisible_p(c->n, divisor)) return c->error = POLYNOMIAL_INVALID;
    mpz_set(c->factor, divisor);
    c->event = event; c->event_a = a; c->event_b = b;
    c->terminal = POLYNOMIAL_FACTOR;
    return c->error = POLYNOMIAL_FACTOR;
}

/* Montgomery differential addition needs x(P-Q) together with x(P)
 * and x(Q). Projective X:Z coordinates avoid inversions during the
 * wheel walk. */
static int polynomial_point_add_body(polynomial_context *c, polynomial_poly *out,
                    const polynomial_poly *p, const polynomial_poly *q,
                    const polynomial_poly *difference)
{
    size_t mark = c->scratch.used;
    polynomial_poly *t;
    if (polynomial_check(c)) return c->error;
    if (!(t = polynomial_temp(c, 6))) goto done;
    mpz_add(t->v[0], p->v[0], p->v[1]);
    mpz_sub(t->v[1], p->v[0], p->v[1]);
    mpz_add(t->v[2], q->v[0], q->v[1]);
    mpz_sub(t->v[3], q->v[0], q->v[1]);
    mpz_mul(t->v[4], t->v[0], t->v[3]);
    mpz_mul(t->v[5], t->v[1], t->v[2]);
    mpz_mod(t->v[4], t->v[4], c->n); mpz_mod(t->v[5], t->v[5], c->n);
    mpz_add(t->v[0], t->v[4], t->v[5]);
    mpz_sub(t->v[1], t->v[4], t->v[5]);
    mpz_mul(t->v[0], t->v[0], t->v[0]);
    mpz_mul(t->v[1], t->v[1], t->v[1]);
    mpz_mod(t->v[0], t->v[0], c->n); mpz_mod(t->v[1], t->v[1], c->n);
    mpz_mul(t->v[0], t->v[0], difference->v[1]);
    mpz_mul(t->v[1], t->v[1], difference->v[0]);
    if (polynomial_resize(c, out, 2)) goto done;
    mpz_mod(out->v[0], t->v[0], c->n); mpz_mod(out->v[1], t->v[1], c->n);
    c->counts[C_POINT]++; c->counts[C_WORK] += 12;
done:
    c->scratch.used = mark;
    return c->error;
}

static int point_double(polynomial_context *c, polynomial_poly *out, const polynomial_poly *p)
{
    size_t mark = c->scratch.used;
    polynomial_poly *t;
    if (polynomial_check(c)) return c->error;
    if (!(t = polynomial_temp(c, 5))) goto done;
    mpz_add(t->v[0], p->v[0], p->v[1]);
    mpz_sub(t->v[1], p->v[0], p->v[1]);
    mpz_mul(t->v[0], t->v[0], t->v[0]); mpz_mod(t->v[0], t->v[0], c->n);
    mpz_mul(t->v[1], t->v[1], t->v[1]); mpz_mod(t->v[1], t->v[1], c->n);
    mpz_sub(t->v[2], t->v[0], t->v[1]);
    mpz_mul(t->v[3], t->v[0], t->v[1]);
    mpz_mul(t->v[4], t->v[2], c->curve_coefficients.v[0]);
    mpz_add(t->v[4], t->v[4], t->v[1]); mpz_mod(t->v[4], t->v[4], c->n);
    mpz_mul(t->v[4], t->v[4], t->v[2]);
    if (polynomial_resize(c, out, 2)) goto done;
    mpz_mod(out->v[0], t->v[3], c->n); mpz_mod(out->v[1], t->v[4], c->n);
    c->counts[C_POINT]++; c->counts[C_WORK] += 10;
done:
    c->scratch.used = mark;
    return c->error;
}

static int polynomial_scalar_body(polynomial_context *c, polynomial_poly *out, uint64_t scalar)
{
    size_t mark = c->scratch.used;
    uint64_t bit;
    polynomial_poly *low, *high, *sum, *doubled;
    if (!scalar) {
        if (polynomial_resize(c, out, 2)) return c->error;
        mpz_set_ui(out->v[0], 1); mpz_set_ui(out->v[1], 0);
        return POLYNOMIAL_OK;
    }
    if (scalar == 1) return polynomial_copy(c, out, &c->point);
    if (!(low = polynomial_temp(c, 2)) || !(high = polynomial_temp(c, 2)) ||
        !(sum = polynomial_temp(c, 2)) || !(doubled = polynomial_temp(c, 2))) goto done;
    if (polynomial_copy(c, low, &c->point) || point_double(c, high, low)) goto done;
    bit = UINT64_C(1) << 63;
    while (!(scalar & bit)) bit >>= 1;
    for (bit >>= 1; bit; bit >>= 1) {
        if (polynomial_point_add(c, sum, low, high, &c->point)) goto done;
        if (scalar & bit) {
            if (point_double(c, doubled, high) || polynomial_copy(c, low, sum) || polynomial_copy(c, high, doubled)) goto done;
        } else if (point_double(c, doubled, low) || polynomial_copy(c, high, sum) || polynomial_copy(c, low, doubled)) goto done;
    }
    polynomial_copy(c, out, low);
done:
    c->scratch.used = mark;
    return c->error;
}

/* Montgomery's batch inversion uses a prefix product and one inverse
 * to normalize many points. The initial GCD covers every denominator,
 * including those omitted from selective normalization. */
static int polynomial_normalize_body(polynomial_context *c, polynomial_poly *out, const polynomial_poly *points,
                    const unsigned char *selected, const uint64_t *labels,
                    unsigned event)
{
    size_t mark = c->scratch.used, count = points->length / 2, i, chosen = 0, index;
    int selective = c->options.selective_normalization;
    polynomial_poly *values, *prefix;
    if (polynomial_check(c)) return c->error;
    if (points->length & 1) return c->error = POLYNOMIAL_INVALID;
    if (!count) return polynomial_resize(c, out, 0);
    if (!(values = polynomial_temp(c, 4)) || !(prefix = polynomial_temp(c, count))) goto done;
    mpz_set_ui(values->v[0], 1);
    for (i = 0; i < count; i++) {
        if (!selective) mpz_set(prefix->v[i], values->v[0]);
        if (selective && i == 0) mpz_set(values->v[0], points->v[1]);
        else mpz_mul(values->v[0], values->v[0], points->v[2 * i + 1]);
        mpz_mod(values->v[0], values->v[0], c->n);
        chosen += selected == NULL || selected[i];
        c->counts[C_NORMALIZE]++; c->counts[C_WORK]++;
    }
    mpz_gcd(values->v[1], values->v[0], c->n); c->counts[C_GCD]++;
    if (mpz_cmp_ui(values->v[1], 1)) {
        if (mpz_cmp(values->v[1], c->n)) {
            polynomial_found(c, values->v[1], event, 0, 0);
            goto done;
        }
        for (i = 0; i < count; i++) {
            if (polynomial_check(c)) goto done;
            c->counts[C_RECOVERY]++; c->counts[C_WORK]++;
            mpz_gcd(values->v[1], points->v[2 * i + 1], c->n); c->counts[C_GCD]++;
            if (mpz_cmp_ui(values->v[1], 1) > 0 && mpz_cmp(values->v[1], c->n) < 0) {
                polynomial_found(c, values->v[1], event + 1, labels ? labels[i] : i, 0);
                goto done;
            }
        }
        c->event = event + 2; c->terminal = POLYNOMIAL_SATURATED;
        c->error = POLYNOMIAL_SATURATED;
        goto done;
    }
    if (polynomial_resize(c, out, chosen)) goto done;
    if (selective && !chosen) goto done;
    index = count;
    if (selective) {
        index = 0;
        for (i = 0; i < count; i++) {
            if (selected && !selected[i]) continue;
            if (index == 0) mpz_set(prefix->v[index], points->v[2 * i + 1]);
            else {
                mpz_mul(prefix->v[index], prefix->v[index - 1], points->v[2 * i + 1]);
                mpz_mod(prefix->v[index], prefix->v[index], c->n);
            }
            index++;
        }
        mpz_set(values->v[0], prefix->v[index - 1]);
    }
    if (!mpz_invert(values->v[0], values->v[0], c->n)) { c->error = POLYNOMIAL_INVALID; goto done; }
    chosen = out->length;
    for (i = count; i > 0; i--) {
        if (selective && selected && !selected[i - 1]) continue;
        index--;
        if (!selective || index) {
            mpz_mul(values->v[2], values->v[0], prefix->v[selective ? index - 1 : index]);
            mpz_mod(values->v[2], values->v[2], c->n);
        } else mpz_set(values->v[2], values->v[0]);
        mpz_mul(values->v[3], points->v[2 * (i - 1)], values->v[2]);
        mpz_mod(values->v[3], values->v[3], c->n);
        if (selected == NULL || selected[i - 1]) {
            chosen--;
            mpz_set(out->v[chosen], values->v[3]);
        }
        if (!selective || index) {
            mpz_mul(values->v[0], values->v[0], points->v[2 * (i - 1) + 1]);
            mpz_mod(values->v[0], values->v[0], c->n);
        }
    }
done:
    c->scratch.used = mark;
    return c->error;
}

int polynomial_point_add(polynomial_context *c, polynomial_poly *out,
                    const polynomial_poly *p, const polynomial_poly *q,
                    const polynomial_poly *difference)
{
    unsigned trace = c->observed ? polynomial_trace_enter(c, P_POINTS) : 0;
    int status = polynomial_point_add_body(c, out, p, q, difference);
    polynomial_trace_leave(c, trace);
    return c->error ? c->error : status;
}

int polynomial_scalar(polynomial_context *c, polynomial_poly *out, uint64_t scalar)
{
    unsigned trace = c->observed ? polynomial_trace_enter(c, P_POINTS) : 0;
    int status = polynomial_scalar_body(c, out, scalar);
    polynomial_trace_leave(c, trace);
    return c->error ? c->error : status;
}

int polynomial_normalize(polynomial_context *c, polynomial_poly *out, const polynomial_poly *points,
                    const unsigned char *selected, const uint64_t *labels,
                    unsigned event)
{
    unsigned trace = c->observed ? polynomial_trace_enter(c, P_NORMALIZATION) : 0;
    int status = polynomial_normalize_body(c, out, points, selected, labels, event);
    polynomial_trace_leave(c, trace);
    return c->error ? c->error : status;
}
