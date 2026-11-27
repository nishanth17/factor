#include "internal.h"

int f3_found(f3_context *c, const mpz_t divisor,
               unsigned event, uint64_t a, uint64_t b)
{
    if (mpz_cmp_ui(divisor, 1) <= 0 || mpz_cmp(divisor, c->n) >= 0 ||
        !mpz_divisible_p(c->n, divisor)) return c->error = F3_INVALID;
    mpz_set(c->factor, divisor);
    c->event = event; c->event_a = a; c->event_b = b;
    c->terminal = F3_FACTOR;
    return c->error = F3_FACTOR;
}

/* Montgomery differential addition needs x(P-Q) together with x(P)
 * and x(Q). Projective X:Z coordinates avoid inversions during the
 * wheel walk. */
static int f3_point_add_body(f3_context *c, f3_poly *out,
                    const f3_poly *p, const f3_poly *q,
                    const f3_poly *difference)
{
    size_t mark = c->scratch.used;
    f3_poly *t;
    if (f3_check(c)) return c->error;
    if (!(t = f3_temp(c, 6))) goto done;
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
    if (f3_resize(c, out, 2)) goto done;
    mpz_mod(out->v[0], t->v[0], c->n); mpz_mod(out->v[1], t->v[1], c->n);
    c->counts[C_POINT]++; c->counts[C_WORK] += 12;
done:
    c->scratch.used = mark;
    return c->error;
}

static int point_double(f3_context *c, f3_poly *out, const f3_poly *p)
{
    size_t mark = c->scratch.used;
    f3_poly *t;
    if (f3_check(c)) return c->error;
    if (!(t = f3_temp(c, 5))) goto done;
    mpz_add(t->v[0], p->v[0], p->v[1]);
    mpz_sub(t->v[1], p->v[0], p->v[1]);
    mpz_mul(t->v[0], t->v[0], t->v[0]); mpz_mod(t->v[0], t->v[0], c->n);
    mpz_mul(t->v[1], t->v[1], t->v[1]); mpz_mod(t->v[1], t->v[1], c->n);
    mpz_sub(t->v[2], t->v[0], t->v[1]);
    mpz_mul(t->v[3], t->v[0], t->v[1]);
    mpz_mul(t->v[4], t->v[2], c->curve_coefficients.v[0]);
    mpz_add(t->v[4], t->v[4], t->v[1]); mpz_mod(t->v[4], t->v[4], c->n);
    mpz_mul(t->v[4], t->v[4], t->v[2]);
    if (f3_resize(c, out, 2)) goto done;
    mpz_mod(out->v[0], t->v[3], c->n); mpz_mod(out->v[1], t->v[4], c->n);
    c->counts[C_POINT]++; c->counts[C_WORK] += 10;
done:
    c->scratch.used = mark;
    return c->error;
}

static int f3_scalar_body(f3_context *c, f3_poly *out, uint64_t scalar)
{
    size_t mark = c->scratch.used;
    uint64_t bit;
    f3_poly *low, *high, *sum, *doubled;
    if (!scalar) {
        if (f3_resize(c, out, 2)) return c->error;
        mpz_set_ui(out->v[0], 1); mpz_set_ui(out->v[1], 0);
        return F3_OK;
    }
    if (scalar == 1) return f3_copy(c, out, &c->point);
    if (!(low = f3_temp(c, 2)) || !(high = f3_temp(c, 2)) ||
        !(sum = f3_temp(c, 2)) || !(doubled = f3_temp(c, 2))) goto done;
    if (f3_copy(c, low, &c->point) || point_double(c, high, low)) goto done;
    bit = UINT64_C(1) << 63;
    while (!(scalar & bit)) bit >>= 1;
    for (bit >>= 1; bit; bit >>= 1) {
        if (f3_point_add(c, sum, low, high, &c->point)) goto done;
        if (scalar & bit) {
            if (point_double(c, doubled, high) || f3_copy(c, low, sum) || f3_copy(c, high, doubled)) goto done;
        } else if (point_double(c, doubled, low) || f3_copy(c, high, sum) || f3_copy(c, low, doubled)) goto done;
    }
    f3_copy(c, out, low);
done:
    c->scratch.used = mark;
    return c->error;
}

/* Montgomery's batch inversion uses a prefix product and one inverse
 * to normalize many points. The initial GCD covers every denominator,
 * including those omitted from selective normalization. */
static int f3_normalize_body(f3_context *c, f3_poly *out, const f3_poly *points,
                    const unsigned char *selected, const uint64_t *labels,
                    unsigned event)
{
    size_t mark = c->scratch.used, count = points->length / 2, i, chosen = 0, index;
    int selective = c->options.selective_normalization;
    f3_poly *values, *prefix;
    if (f3_check(c)) return c->error;
    if (points->length & 1) return c->error = F3_INVALID;
    if (!count) return f3_resize(c, out, 0);
    if (!(values = f3_temp(c, 4)) || !(prefix = f3_temp(c, count))) goto done;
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
            f3_found(c, values->v[1], event, 0, 0);
            goto done;
        }
        for (i = 0; i < count; i++) {
            if (f3_check(c)) goto done;
            c->counts[C_RECOVERY]++; c->counts[C_WORK]++;
            mpz_gcd(values->v[1], points->v[2 * i + 1], c->n); c->counts[C_GCD]++;
            if (mpz_cmp_ui(values->v[1], 1) > 0 && mpz_cmp(values->v[1], c->n) < 0) {
                f3_found(c, values->v[1], event + 1, labels ? labels[i] : i, 0);
                goto done;
            }
        }
        c->event = event + 2; c->terminal = F3_SATURATED;
        c->error = F3_SATURATED;
        goto done;
    }
    if (f3_resize(c, out, chosen)) goto done;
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
    if (!mpz_invert(values->v[0], values->v[0], c->n)) { c->error = F3_INVALID; goto done; }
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

int f3_point_add(f3_context *c, f3_poly *out,
                    const f3_poly *p, const f3_poly *q,
                    const f3_poly *difference)
{
    unsigned trace = c->observed ? f3_trace_enter(c, P_POINTS) : 0;
    int status = f3_point_add_body(c, out, p, q, difference);
    f3_trace_leave(c, trace);
    return c->error ? c->error : status;
}

int f3_scalar(f3_context *c, f3_poly *out, uint64_t scalar)
{
    unsigned trace = c->observed ? f3_trace_enter(c, P_POINTS) : 0;
    int status = f3_scalar_body(c, out, scalar);
    f3_trace_leave(c, trace);
    return c->error ? c->error : status;
}

int f3_normalize(f3_context *c, f3_poly *out, const f3_poly *points,
                    const unsigned char *selected, const uint64_t *labels,
                    unsigned event)
{
    unsigned trace = c->observed ? f3_trace_enter(c, P_NORMALIZATION) : 0;
    int status = f3_normalize_body(c, out, points, selected, labels, event);
    f3_trace_leave(c, trace);
    return c->error ? c->error : status;
}
