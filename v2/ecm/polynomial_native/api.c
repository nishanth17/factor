#include "internal.h"

/* Standalone polynomial callers use a fixed-width coefficient transport.
 * A continuation publishes its durable remainder through polynomial_state. */
int polynomial_execute(polynomial_context *c, unsigned operation,
                   const unsigned char *a, size_t acount,
                   const unsigned char *b, size_t bcount,
                   size_t start, size_t stop)
{
    return polynomial_execute_repeat(c, operation, a, acount, b, bcount, start, stop, 1);
}

int polynomial_execute_repeat(polynomial_context *c, unsigned operation,
                   const unsigned char *a, size_t acount,
                   const unsigned char *b, size_t bcount,
                   size_t start, size_t stop, unsigned repeats)
{
    polynomial_poly *left, *right, *result;
    int status;
    unsigned trace, iteration;
    if (!c || operation > POLYNOMIAL_NEGATE || !repeats || repeats > 100000) return POLYNOMIAL_INVALID;
    if (atomic_exchange(&c->busy, 1)) return POLYNOMIAL_BUSY;
    trace = c->observed ? polynomial_trace_enter(c, P_TRANSPORT) : 0;
    c->error = 0;
    c->last_poll_ns = 0; c->poll_actions = 0;
    c->scratch.used = c->buffers_used = 0;
    c->output.length = 0;
    if (polynomial_check(c)) goto done;
    if (!(left = polynomial_temp(c, 1)) || !(right = polynomial_temp(c, 0)) ||
        !(result = polynomial_temp(c, 0)) || polynomial_import(c, left, a, acount)) goto done;
    if (bcount && polynomial_import(c, right, b, bcount)) goto done;
    for (iteration = 0; iteration < repeats; iteration++) {
      if (polynomial_check(c)) goto done;
      switch (operation) {
    case POLYNOMIAL_MUL: polynomial_multiply(c, result, left, right); break;
    case POLYNOMIAL_WINDOW: polynomial_window(c, result, left, right, start, stop); break;
    case POLYNOMIAL_MONIC: polynomial_monic(c, result, left, right); break;
    case POLYNOMIAL_INVERSE: polynomial_inverse(c, result, left, stop); break;
    case POLYNOMIAL_REMAINDER: polynomial_remainder(c, result, left, right, NULL); break;
    case POLYNOMIAL_EVALUATE: polynomial_evaluate(c, result, left, right); break;
    case POLYNOMIAL_NEGATE: polynomial_negate_roots(c, result, left); break;
    default: c->error = POLYNOMIAL_INVALID;
      }
      if (c->error) goto done;
    }
    if (!polynomial_check(c)) polynomial_copy(c, &c->output, result);
done:
    polynomial_trace_leave(c, trace);
    status = c->error;
    c->scratch.used = c->buffers_used = 0;
    if (status) c->output.length = 0;
    atomic_store(&c->busy, 0);
    return status;
}

int polynomial_state(polynomial_context *c, uint32_t *next, unsigned *ready)
{
    int status;
    if (!c || !next || !ready || !c->begun) return POLYNOMIAL_INVALID;
    if (atomic_exchange(&c->busy, 1)) return POLYNOMIAL_BUSY;
    /* Export only canonical durable state. Derived point/tree plans remain
     * native, and neither exporting nor reading a pointer resumes a search. */
    c->error = 0;
    status = polynomial_copy(c, &c->output, &c->h);
    *next = c->next;
    *ready = c->ready;
    atomic_store(&c->busy, 0);
    return status;
}

int polynomial_factor(polynomial_context *c, unsigned char *out, size_t bytes)
{
    polynomial_poly factor;
    int status;
    if (!c || !out || bytes != c->width) return POLYNOMIAL_INVALID;
    if (atomic_exchange(&c->busy, 1)) return POLYNOMIAL_BUSY;
    factor.v = &c->factor; factor.length = factor.capacity = 1;
    c->error = 0;
    status = polynomial_copy(c, &c->output, &factor);
    atomic_store(&c->busy, 0);
    return status ? status : polynomial_output(c, out, bytes);
}

int polynomial_event(const polynomial_context *c, unsigned *event, uint64_t *a, uint64_t *b)
{
    if (!c || !event || !a || !b || c->busy) return POLYNOMIAL_INVALID;
    *event = c->event; *a = c->event_a; *b = c->event_b;
    return POLYNOMIAL_OK;
}
