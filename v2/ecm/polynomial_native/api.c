#include "internal.h"

/* Standalone polynomial callers use a fixed-width coefficient transport.
 * A continuation publishes its durable remainder through f3_state. */
int f3_polynomial(f3_context *c, unsigned operation,
                   const unsigned char *a, size_t acount,
                   const unsigned char *b, size_t bcount,
                   size_t start, size_t stop)
{
    return f3_polynomial_repeat(c, operation, a, acount, b, bcount, start, stop, 1);
}

int f3_polynomial_repeat(f3_context *c, unsigned operation,
                   const unsigned char *a, size_t acount,
                   const unsigned char *b, size_t bcount,
                   size_t start, size_t stop, unsigned repeats)
{
    f3_poly *left, *right, *result;
    int status;
    unsigned trace, iteration;
    if (!c || operation > F3_NEGATE || !repeats || repeats > 100000) return F3_INVALID;
    if (atomic_exchange(&c->busy, 1)) return F3_BUSY;
    trace = c->observed ? f3_trace_enter(c, P_TRANSPORT) : 0;
    c->error = 0;
    c->last_poll_ns = 0; c->poll_actions = 0;
    c->scratch.used = c->buffers_used = 0;
    c->output.length = 0;
    if (f3_check(c)) goto done;
    if (!(left = f3_temp(c, 1)) || !(right = f3_temp(c, 0)) ||
        !(result = f3_temp(c, 0)) || f3_import(c, left, a, acount)) goto done;
    if (bcount && f3_import(c, right, b, bcount)) goto done;
    for (iteration = 0; iteration < repeats; iteration++) {
      if (f3_check(c)) goto done;
      switch (operation) {
    case F3_MUL: f3_multiply(c, result, left, right); break;
    case F3_WINDOW: f3_window(c, result, left, right, start, stop); break;
    case F3_MONIC: f3_monic(c, result, left, right); break;
    case F3_INVERSE: f3_inverse(c, result, left, stop); break;
    case F3_REMAINDER: f3_remainder(c, result, left, right, NULL); break;
    case F3_EVALUATE: f3_evaluate(c, result, left, right); break;
    case F3_NEGATE: f3_negate_roots(c, result, left); break;
    default: c->error = F3_INVALID;
      }
      if (c->error) goto done;
    }
    if (!f3_check(c)) f3_copy(c, &c->output, result);
done:
    f3_trace_leave(c, trace);
    status = c->error;
    c->scratch.used = c->buffers_used = 0;
    if (status) c->output.length = 0;
    atomic_store(&c->busy, 0);
    return status;
}

int f3_state(f3_context *c, uint32_t *next, unsigned *ready)
{
    int status;
    if (!c || !next || !ready || !c->begun) return F3_INVALID;
    if (atomic_exchange(&c->busy, 1)) return F3_BUSY;
    /* Export only canonical durable state. Derived point/tree plans remain
     * native, and neither exporting nor reading a pointer resumes a search. */
    c->error = 0;
    status = f3_copy(c, &c->output, &c->h);
    *next = c->next;
    *ready = c->ready;
    atomic_store(&c->busy, 0);
    return status;
}

int f3_factor(f3_context *c, unsigned char *out, size_t bytes)
{
    f3_poly factor;
    int status;
    if (!c || !out || bytes != c->width) return F3_INVALID;
    if (atomic_exchange(&c->busy, 1)) return F3_BUSY;
    factor.v = &c->factor; factor.length = factor.capacity = 1;
    c->error = 0;
    status = f3_copy(c, &c->output, &factor);
    atomic_store(&c->busy, 0);
    return status ? status : f3_output(c, out, bytes);
}

int f3_event(const f3_context *c, unsigned *event, uint64_t *a, uint64_t *b)
{
    if (!c || !event || !a || !b || c->busy) return F3_INVALID;
    *event = c->event; *a = c->event_a; *b = c->event_b;
    return F3_OK;
}
