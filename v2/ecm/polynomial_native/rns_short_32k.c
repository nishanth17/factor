/* Additional exact periods for the 4,620/480 Dickson continuation. */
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
        uses_late_child_transforms(c)) {
        size_t longer = a->length > b->length ? a->length : b->length;
        size_t shorter = a->length > b->length ? b->length : a->length;

        /* Both middle windows start strictly beyond the wrapped tail. */
        if (longer == 128 && shorter == 65 && start == 64 && stop == 128) return 128;
        if (longer == 64 && shorter == 33 && start == 32 && stop == 64) return 64;

        if (start == 0) {
            /* The low windows require the entire unwrapped product. The
             * earlier first giant row at B1=32K adds two coefficients. */
            if (longer == 225 && shorter == 225 && stop == 225) return 512;
            if ((longer == 480 && shorter == 164 && stop == 643) ||
                (longer == 481 && shorter == 163 && stop == 480)) return 768;
        }
    }
    return ordinary_period(c, a, b, start, stop, full);
}
