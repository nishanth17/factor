/* This image uses the same affine formulas and seeding as ordinary cubic ECM. */
#define polynomial_cubic_roots polynomial_cubic_roots_reseeded
#include "cubic.c"
#undef polynomial_cubic_roots

#include <string.h>

enum {
    CURSOR_COORDINATE_WORDS = 4,
    CURSOR_POINT_WORDS = 2 * CURSOR_COORDINATE_WORDS + 1,
    CURSOR_WORDS = (CUBIC_LANES * CUBIC_DEGREE + 1) * CURSOR_POINT_WORDS + 1,
};

static void store_point(mp_limb_t *words, const cubic_point *point)
{
    words[0] = point->infinity;
    if (point->infinity) {
        memset(words + 1, 0, 2 * CURSOR_COORDINATE_WORDS * sizeof(*words));
    } else {
        memcpy(words + 1, point->x.limb, CURSOR_COORDINATE_WORDS * sizeof(*words));
        memcpy(words + 1 + CURSOR_COORDINATE_WORDS, point->y.limb,
               CURSOR_COORDINATE_WORDS * sizeof(*words));
    }
}

static void load_point(cubic_point *point, const mp_limb_t *words)
{
    point->infinity = words[0] != 0;
    memcpy(point->x.limb, words + 1, CURSOR_COORDINATE_WORDS * sizeof(*words));
    memcpy(point->y.limb, words + 1 + CURSOR_COORDINATE_WORDS,
           CURSOR_COORDINATE_WORDS * sizeof(*words));
}

static void store_cursor(polynomial_context *c, const cubic_progression work[CUBIC_LANES])
{
    /* The owner already reserves its giant cursor for this recurrence.
     * A high sentinel gives its packed limb payload a fixed GMP size. */
    mpz_ptr value = c->giant_cursor.v[0];
    mp_limb_t *words = mpz_limbs_write(value, CURSOR_WORDS);
    for (unsigned lane = 0; lane < CUBIC_LANES; ++lane) {
        for (unsigned order = 0; order < CUBIC_DEGREE; ++order) {
            store_point(words, &work[lane].point[order]);
            words += CURSOR_POINT_WORDS;
        }
    }

    /* The third finite difference of D3 is independent of the starting
     * row and remains fixed while advancing any lane. */
    store_point(words, &work[0].point[CUBIC_DEGREE]);
    words[CURSOR_POINT_WORDS] = 1;
    mpz_limbs_finish(value, CURSOR_WORDS);
    c->giant_cursor.length = 1;
}

static void load_cursor(polynomial_context *c, cubic_progression work[CUBIC_LANES],
                        uint32_t first, uint32_t stride)
{
    const mp_limb_t *words = mpz_limbs_read(c->giant_cursor.v[0]);
    const mp_limb_t *third = words + CUBIC_LANES * CUBIC_DEGREE * CURSOR_POINT_WORDS;

    for (unsigned lane = 0; lane < CUBIC_LANES; ++lane) {
        work[lane].position = first - stride + lane * c->wheel;
        work[lane].degree = CUBIC_DEGREE;
        for (unsigned order = 0; order < CUBIC_DEGREE; ++order) {
            load_point(&work[lane].point[order], words);
            words += CURSOR_POINT_WORDS;
        }
        load_point(&work[lane].point[CUBIC_DEGREE], third);
    }
}

int polynomial_cubic_roots(polynomial_context *c, polynomial_poly *out, uint32_t first_giant,
                   uint32_t stop_giant)
{
    /* The configured first block spans ten complete 48-lane groups.
     * Only a live block has first_giant == next. Recovery replays start
     * from independent seeds after the polynomial has settled. */
    const bool scope = c->execution == POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE &&
        c->extension == 3 && c->width >= 30 && c->width <= 32 && c->b1 == 32000 &&
        c->b2 == 3000000 && c->wheel == 4620 && c->block == 480;
    const bool first_block = first_giant == c->first && stop_giant == c->first + c->block;
    const bool second_block = first_giant == c->first + c->block &&
        stop_giant == c->last + 1 && c->giant_cursor.length == 1 &&
        mpz_size(c->giant_cursor.v[0]) == CURSOR_WORDS;
    if (!scope || first_giant != c->next || (!first_block && !second_block)) {
        return polynomial_cubic_roots_reseeded(c, out, first_giant, stop_giant);
    }

    unsigned phase = c->observed ? polynomial_trace_enter(c, P_POINTS) : 0;
    const uint32_t first = first_giant * c->wheel;
    const uint32_t stop = stop_giant * c->wheel;
    const uint32_t stride = CUBIC_LANES * c->wheel;
    const size_t expected = stop_giant - first_giant;
    cubic_progression work[CUBIC_LANES];
    cubic_curve curve;
    mpz_init(curve.scratch);

    if (initialize(c, &curve) || polynomial_resize(c, out, expected)) goto done;
    if (first_block) {
        unsigned lanes = 0;
        if (seed(c, &curve, work, &lanes, first, c->wheel,
                 first + stride, stride, false)) goto done;
    } else {
        /* Advance a private copy so an interrupted block can retry
         * from the last group of its predecessor. */
        load_cursor(c, work, first, stride);
        if (advance(c, &curve, work, CUBIC_LANES, stop, stride)) goto done;
    }

    size_t written = 0;
    while (written < expected) {
        if (polynomial_check(c)) goto done;
        for (unsigned lane = 0; lane < CUBIC_LANES && written < expected; ++lane) {
            if (work[lane].point[0].infinity) {
                saturated(c, 32, work[lane].position);
                goto done;
            }
            ref_decode(out->v[written++], &work[lane].point[0].x, &curve.mod);
            c->counts[C_NORMALIZE]++;
            c->counts[C_WORK]++;
        }
        if (written < expected && advance(c, &curve, work, CUBIC_LANES, stop, stride)) goto done;
    }

    /* The second block can see this snapshot only after continuation.c
     * commits the first block's polynomial and advances next. */
    if (first_block) store_cursor(c, work);
done:
    mpz_clear(curve.scratch);
    polynomial_trace_leave(c, phase);
    return c->error;
}
