/* Exact short periods for the 33-byte 32K/3M direct handoff. */
#include "internal.h"

static size_t ordinary_period(const polynomial_context *, const polynomial_poly *,
                              const polynomial_poly *, size_t, size_t, size_t);

#define polynomial_rns_period ordinary_period
#include "rns.c"
#undef polynomial_rns_period

size_t polynomial_rns_period(const polynomial_context *c, const polynomial_poly *a, const polynomial_poly *b,
                     size_t start, size_t stop, size_t full)
{
    if (c->begun && c->options.decode_window && !c->options.packing &&
        c->execution == POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE &&
        c->extension == 3 && c->wheel == 4620 && c->block == 480) {
        size_t longer = a->length > b->length ? a->length : b->length;
        size_t shorter = a->length > b->length ? b->length : a->length;
        bool direct = c->width == 33 && c->b1 == 32000;

        /* Match only the priced windows. A cyclic period must hold both
         * operands and the read window, with full-period <= start. */
        if (direct) {
            size_t period = late_child_period(longer, shorter, start, stop);
            if (period) return period;
        }
        if (direct || uses_late_child_transforms(c)) {
            if (longer == 480 && shorter == 164 && start == 0 && stop == 643) return 768;
            if (longer == 481 && shorter == 163 && start == 0 && stop == 480) return 768;
            if (longer == 128 && shorter == 65 && start == 64 && stop == 128) return 128;
            if (longer == 64 && shorter == 33 && start == 32 && stop == 64) return 64;
            if (longer == 225 && shorter == 225 && start == 0 && stop == 225) return 512;
        }
    }
    return ordinary_period(c, a, b, start, stop, full);
}
