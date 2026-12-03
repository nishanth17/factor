#include "internal.h"
#include <time.h>

uint64_t polynomial_now(polynomial_context *c, int cpu)
{
    struct timespec value;
    if (clock_gettime(cpu ? CLOCK_PROCESS_CPUTIME_ID : CLOCK_MONOTONIC, &value)) {
        c->error = POLYNOMIAL_INVALID;
        return 0;
    }
    return (uint64_t)value.tv_sec * UINT64_C(1000000000) + value.tv_nsec;
}

/* Record exclusive phase costs by subtracting nested child intervals.
 * Only an explicit diagnostic run enables the phase clocks. */
unsigned polynomial_trace_enter(polynomial_context *c, unsigned phase)
{
    polynomial_frame *frame;
    if (!c->observed) return 0;
    if (phase >= P_COUNT || c->trace_depth == 128) {
        c->error = POLYNOMIAL_INVALID;
        return 0;
    }
    frame = &c->trace_stack[c->trace_depth++];
    frame->phase = phase;
    frame->wall = polynomial_now(c, 0); frame->cpu = polynomial_now(c, 1);
    frame->children_wall = frame->children_cpu = 0;
    return c->trace_depth;
}

void polynomial_trace_leave(polynomial_context *c, unsigned token)
{
    polynomial_frame *frame, *parent;
    uint64_t wall, cpu;
    if (!token) return;
    if (c->trace_depth != token) { c->error = POLYNOMIAL_INVALID; return; }
    frame = &c->trace_stack[--c->trace_depth];
    wall = polynomial_now(c, 0) - frame->wall;
    cpu = polynomial_now(c, 1) - frame->cpu;
    if (wall < frame->children_wall || cpu < frame->children_cpu) {
        c->error = POLYNOMIAL_INVALID;
        return;
    }
    c->phase_wall[frame->phase] += wall - frame->children_wall;
    c->phase_cpu[frame->phase] += cpu - frame->children_cpu;
    if (c->trace_depth) {
        parent = &c->trace_stack[c->trace_depth - 1];
        parent->children_wall += wall; parent->children_cpu += cpu;
    }
}

int polynomial_observe(polynomial_context *c, unsigned enabled)
{
    if (!c || enabled > 1) return POLYNOMIAL_INVALID;
    if (atomic_exchange(&c->busy, 1)) return POLYNOMIAL_BUSY;
    c->observed = enabled;
    atomic_store(&c->busy, 0);
    return POLYNOMIAL_OK;
}

uint64_t polynomial_phase_counter(const polynomial_context *c, unsigned phase, unsigned cpu)
{
    if (!c || phase >= P_COUNT || cpu > 1) return 0;
    return cpu ? c->phase_cpu[phase] : c->phase_wall[phase];
}

uint64_t polynomial_poly_bytes(const polynomial_poly *p)
{
    size_t i;
    uint64_t total = p->capacity * sizeof(mpz_t);
    /* GMP's public mpz representation is pinned by the header/build receipt.
     * This counts owned limb capacities, excluding allocator bookkeeping and
     * GMP's transient multiplication scratch; sampled tree RSS covers those. */
    for (i = 0; i < p->capacity; i++)
        total += (uint64_t)p->v[i][0]._mp_alloc * sizeof(mp_limb_t);
    return total;
}

uint64_t polynomial_heap_counter(const polynomial_context *c, unsigned category)
{
    size_t i;
    uint64_t total;
    if (!c) return 0;
    if (category == 0)
        return sizeof(*c) + c->scratch.capacity * sizeof(polynomial_poly *) +
            c->scratch.count * sizeof(polynomial_poly) + c->baby_capacity * sizeof(unsigned);
    if (category == 1)
        return (uint64_t)(c->n[0]._mp_alloc + c->factor[0]._mp_alloc +
            c->coefficient_square[0]._mp_alloc) * sizeof(mp_limb_t) +
            polynomial_poly_bytes(&c->output) + polynomial_poly_bytes(&c->roots) +
            polynomial_poly_bytes(&c->h) + polynomial_poly_bytes(&c->inverse) +
            polynomial_poly_bytes(&c->point) + polynomial_poly_bytes(&c->curve_coefficients) +
            polynomial_poly_bytes(&c->giant_cursor);
    total = 0;
    if (category == 2) {
        for (i = 0; i < c->scratch.count; i++) total += polynomial_poly_bytes(c->scratch.slots[i]);
    } else if (category == 3) {
        for (i = 0; i < 24; i++) total += c->buffers[i].capacity;
    } else if (category == 4)
        total = polynomial_tree_bytes(c->tree) + polynomial_tree_bytes(c->working_tree);
    else if (category == 5) total = polynomial_cache_bytes(c);
    else if (category == 6) total = polynomial_rns_bytes(c);
    return total;
}

uint64_t polynomial_retained_bytes(const polynomial_context *c)
{
    unsigned i;
    uint64_t total = 0;
    for (i = 0; i < 7; i++) total += polynomial_heap_counter(c, i);
    return total;
}
