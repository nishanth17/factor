#include "internal.h"

static size_t smaller(size_t a, size_t b) { return a < b ? a : b; }
static size_t larger(size_t a, size_t b) { return a > b ? a : b; }

static int zero(f3_context *c, f3_poly *out, size_t length)
{
    size_t i;
    if (f3_resize(c, out, length)) return c->error;
    for (i = 0; i < length; i++) mpz_set_ui(out->v[i], 0);
    return F3_OK;
}

static int add_parts(f3_context *c, f3_poly *out,
                     const f3_poly *a, const f3_poly *b, int sign)
{
    size_t i, length = larger(a->length, b->length);
    if (zero(c, out, length)) return c->error;
    for (i = 0; i < length; i++) {
        if (i < a->length) mpz_set(out->v[i], a->v[i]);
        if (i < b->length) {
            if (sign > 0) mpz_add(out->v[i], out->v[i], b->v[i]);
            else mpz_sub(out->v[i], out->v[i], b->v[i]);
        }
        mpz_mod(out->v[i], out->v[i], c->n);
    }
    c->counts[C_WORK] += length;
    return F3_OK;
}

static int f3_multiply_body(f3_context *c, f3_poly *out,
                 const f3_poly *a, const f3_poly *b)
{
    size_t i, j, length;
    const f3_poly *swap;
    if (f3_check(c)) return c->error;
    if (!a->length || !b->length || out == a || out == b)
        return c->error = F3_INVALID;
    length = a->length + b->length - 1;
    if (c->options.small_kernels) {
        if (a->length == 1 && mpz_cmp_ui(a->v[0], 1) == 0) {
            if (!f3_copy(c, out, b)) f3_trim(out);
            return c->error;
        }
        if (b->length == 1 && mpz_cmp_ui(b->v[0], 1) == 0) {
            if (!f3_copy(c, out, a)) f3_trim(out);
            return c->error;
        }
        if (a->length == 2 && b->length == 2 &&
            mpz_cmp_ui(a->v[1], 1) == 0 && mpz_cmp_ui(b->v[1], 1) == 0) {
            if (f3_resize(c, out, 3)) return c->error;
            mpz_mul(out->v[0], a->v[0], b->v[0]);
            mpz_mod(out->v[0], out->v[0], c->n);
            mpz_add(out->v[1], a->v[0], b->v[0]);
            mpz_mod(out->v[1], out->v[1], c->n);
            mpz_set_ui(out->v[2], 1);
            c->counts[C_SCHOOLBOOK]++;
            c->counts[C_WORK] += 4;
            return F3_OK;
        }
        if (a->length > b->length && b->length <= 8) {
            swap = a; a = b; b = swap;
        }
    }
    if (smaller(a->length, b->length) > 8) {
        if (f3_packed(c, out, a, b, 0, length)) return c->error;
        f3_trim(out);
        return F3_OK;
    }
    if (zero(c, out, length)) return c->error;
    for (i = 0; i < a->length; i++) {
        if (f3_check(c)) return c->error;
        for (j = 0; j < b->length; j++) mpz_addmul(out->v[i + j], a->v[i], b->v[j]);
        c->counts[C_SCHOOLBOOK] += b->length;
        c->counts[C_WORK] += b->length;
    }
    for (i = 0; i < length; i++) mpz_mod(out->v[i], out->v[i], c->n);
    c->counts[C_WORK] += length;
    f3_trim(out);
    return F3_OK;
}

static int f3_monic_body(f3_context *c, f3_poly *out,
              const f3_poly *a, const f3_poly *b)
{
    size_t mark = c->scratch.used, i, da, db;
    f3_poly *al, *bl, *product;
    if (!a->length || !b->length || mpz_cmp_ui(a->v[a->length - 1], 1) ||
        mpz_cmp_ui(b->v[b->length - 1], 1)) return c->error = F3_INVALID;
    da = a->length - 1; db = b->length - 1;
    if (!da) return f3_copy(c, out, b);
    if (!db) return f3_copy(c, out, a);
    if (c->options.small_kernels && da == 1 && db == 1) return f3_multiply(c, out, a, b);
    if (!(al = f3_temp(c, da)) || !(bl = f3_temp(c, db)) ||
        !(product = f3_temp(c, 1))) goto done;
    if (f3_slice(c, al, a, 0, da, 0) || f3_slice(c, bl, b, 0, db, 0) ||
        f3_multiply(c, product, al, bl) || zero(c, out, da + db + 1)) goto done;
    for (i = 0; i < product->length; i++) mpz_set(out->v[i], product->v[i]);
    for (i = 0; i < da; i++) mpz_add(out->v[i + db], out->v[i + db], a->v[i]);
    for (i = 0; i < db; i++) mpz_add(out->v[i + da], out->v[i + da], b->v[i]);
    for (i = 0; i < da + db; i++) mpz_mod(out->v[i], out->v[i], c->n);
    mpz_set_ui(out->v[da + db], 1);
    c->counts[C_WORK] += da + db;
done:
    c->scratch.used = mark;
    return c->error;
}

/* Transposed Karatsuba: out[i] = sum_j a[i+j]*b[j], including uneven
 * zero-padded halves. Every temporary stays canonical over Z/nZ. */
static int middle(f3_context *c, f3_poly *out,
                   const f3_poly *a, const f3_poly *b)
{
    size_t mark = c->scratch.used, size = b->length, half, i;
    f3_poly *reverse, *product, *ap, *bp, *mid, *low, *high;
    f3_poly *b0, *b1, *both, *u, *v, *w;
    if (f3_check(c)) return c->error;
    c->counts[C_MIDDLE]++;
    if (size <= c->options.middle_cutoff) {
        if (!(reverse = f3_temp(c, size)) || !(product = f3_temp(c, 1))) goto done;
        if (f3_slice(c, reverse, b, 0, size, 1)) goto done;
        if (c->options.decode_window && size > 8) {
            f3_packed(c, out, a, reverse, size - 1, 2 * size - 1);
        } else if (!f3_multiply(c, product, a, reverse)) {
            f3_slice(c, out, product, size - 1, size, 0);
        }
        goto done;
    }
    half = (size + 1) / 2;
    if (!(ap = f3_temp(c, 4 * half - 1)) || !(bp = f3_temp(c, 2 * half)) ||
        !(mid = f3_temp(c, 2 * half - 1)) || !(low = f3_temp(c, 2 * half - 1)) ||
        !(high = f3_temp(c, 2 * half - 1)) || !(b0 = f3_temp(c, half)) ||
        !(b1 = f3_temp(c, half)) || !(both = f3_temp(c, half)) ||
        !(u = f3_temp(c, 1)) || !(v = f3_temp(c, 1)) || !(w = f3_temp(c, 1))) goto done;
    if (f3_slice(c, ap, a, 0, 4 * half - 1, 0) ||
        f3_slice(c, bp, b, 0, 2 * half, 0) ||
        f3_slice(c, mid, ap, half, 2 * half - 1, 0) ||
        f3_slice(c, low, ap, 0, 2 * half - 1, 0) ||
        f3_slice(c, high, ap, 2 * half, 2 * half - 1, 0) ||
        f3_slice(c, b0, bp, 0, half, 0) || f3_slice(c, b1, bp, half, half, 0)) goto done;
    for (i = 0; i < 2 * half - 1; i++) {
        mpz_sub(low->v[i], low->v[i], mid->v[i]); mpz_mod(low->v[i], low->v[i], c->n);
        mpz_sub(high->v[i], high->v[i], mid->v[i]); mpz_mod(high->v[i], high->v[i], c->n);
    }
    if (add_parts(c, both, b0, b1, 1) || middle(c, u, low, b0) ||
        middle(c, v, high, b1) || middle(c, w, mid, both) || f3_resize(c, out, size)) goto done;
    for (i = 0; i < size; i++) {
        mpz_add(out->v[i], i < half ? u->v[i] : v->v[i - half], w->v[i % half]);
        mpz_mod(out->v[i], out->v[i], c->n);
    }
done:
    c->scratch.used = mark;
    return c->error;
}

static int clipped(f3_context *, f3_poly *, const f3_poly *, const f3_poly *, size_t, size_t);

static int window_accumulate(f3_context *c, f3_poly *out,
                             const f3_poly *a, const f3_poly *b,
                             size_t offset, size_t start, size_t stop)
{
    size_t mark = c->scratch.used, i, j, split, lo, hi, end = offset + a->length + b->length - 1;
    f3_poly *product, *left, *right;
    const f3_poly *swap;
    if (f3_check(c)) return c->error;
    if (offset >= stop || end <= start) return F3_OK;
    if (start <= offset && end <= stop) {
        if (!(product = f3_temp(c, 1)) || f3_multiply(c, product, a, b)) goto done;
        for (i = 0; i < product->length; i++) mpz_add(out->v[offset - start + i], out->v[offset - start + i], product->v[i]);
    } else if (smaller(a->length, b->length) <= 8) {
        for (i = 0; i < a->length; i++) {
            lo = start > offset + i ? start - offset - i : 0;
            hi = smaller(b->length, stop > offset + i ? stop - offset - i : 0);
            for (j = lo; j < hi; j++) mpz_addmul(out->v[offset + i + j - start], a->v[i], b->v[j]);
            if (f3_check(c)) goto done;
        }
    } else {
        if (a->length < b->length) { swap = a; a = b; b = swap; }
        split = a->length / 2;
        if (!(left = f3_temp(c, split)) || !(right = f3_temp(c, a->length - split))) goto done;
        if (f3_slice(c, left, a, 0, split, 0) ||
            f3_slice(c, right, a, split, a->length - split, 0) ||
            window_accumulate(c, out, left, b, offset, start, stop) ||
            window_accumulate(c, out, right, b, offset + split, start, stop)) goto done;
    }
done:
    c->scratch.used = mark;
    return c->error;
}

static int f3_window_body(f3_context *c, f3_poly *out, const f3_poly *a,
               const f3_poly *b, size_t start, size_t stop)
{
    size_t mark = c->scratch.used, length, i, alo, ahi, blo, bhi, shift;
    f3_poly *ac, *bc, *product, *reverse;
    const f3_poly *swap;
    if (f3_check(c)) return c->error;
    if (!a->length || !b->length || start > stop || stop > 32769 || out == a || out == b)
        return c->error = F3_INVALID;
    c->counts[C_WINDOWS]++;
    length = a->length + b->length - 1;
    if (start == stop || start >= length) return zero(c, out, stop - start);
    if (c->options.crop_windows) {
        alo = start >= b->length ? start - b->length + 1 : 0;
        blo = start >= a->length ? start - a->length + 1 : 0;
        ahi = smaller(a->length, stop); bhi = smaller(b->length, stop);
        if (alo || blo || ahi != a->length || bhi != b->length) {
            if (!(ac = f3_temp(c, ahi - alo)) || !(bc = f3_temp(c, bhi - blo))) goto done;
            if (f3_slice(c, ac, a, alo, ahi - alo, 0) || f3_slice(c, bc, b, blo, bhi - blo, 0)) goto done;
            shift = alo + blo;
            a = ac; b = bc; start -= shift; stop -= shift;
        }
    }
    if (c->options.products == 0) {
        if (c->options.decode_window && smaller(a->length, b->length) > 8)
            f3_packed(c, out, a, b, start, stop);
        else if ((product = f3_temp(c, 1)) && !f3_multiply(c, product, a, b))
            f3_slice(c, out, product, start, stop - start, 0);
    } else if (c->options.products == 2) {
        clipped(c, out, a, b, start, stop);
    } else {
        if (a->length < b->length) { swap = a; a = b; b = swap; }
        if (a->length == 2 * b->length - 1 && start == b->length - 1 && stop == 2 * b->length - 1) {
            if (!(reverse = f3_temp(c, b->length)) || f3_slice(c, reverse, b, 0, b->length, 1)) goto done;
            middle(c, out, a, reverse);
        } else if (!zero(c, out, stop - start) && !window_accumulate(c, out, a, b, 0, start, stop)) {
            for (i = 0; i < out->length; i++) mpz_mod(out->v[i], out->v[i], c->n);
        }
    }
done:
    c->scratch.used = mark;
    return c->error;
}

static int clipped_piece(f3_context *c, f3_poly *out,
                          const f3_poly *a, const f3_poly *b,
                          size_t start, size_t stop, size_t shift0,
                          size_t shift1, size_t *offset)
{
    int64_t lo, hi, first = INT64_MAX, last = 0;
    size_t shifts[2] = {shift0, shift1}, i, length = a->length + b->length - 1;
    for (i = 0; i < 2; i++) {
        lo = (int64_t)start - (int64_t)shifts[i];
        hi = (int64_t)stop - (int64_t)shifts[i];
        if (lo < 0) lo = 0;
        if (hi > (int64_t)length) hi = (int64_t)length;
        if (lo < hi) {
            if (lo < first) first = lo;
            if (hi > last) last = hi;
        }
    }
    if (first == INT64_MAX) { *offset = 0; return zero(c, out, 0); }
    *offset = (size_t)first;
    return clipped(c, out, a, b, (size_t)first, (size_t)last);
}

/* Karatsuba decomposes the result into low, high and cross terms. The
 * clipped version recurses only on ranges whose shifted contributions
 * can intersect the requested coefficient window. */
static int clipped(f3_context *c, f3_poly *out,
                    const f3_poly *a, const f3_poly *b,
                    size_t start, size_t stop)
{
    size_t mark = c->scratch.used, length = a->length + b->length - 1;
    size_t half, i, j, lo, hi, begin, offsets[5], shifts[5];
    int needs_middle, signs[5] = {1, 1, 1, -1, -1};
    f3_poly *al, *ah, *bl, *bh, *am, *bm, *low, *high, *mid, *product;
    f3_poly *parts[5];
    if (f3_check(c)) return c->error;
    c->counts[C_CLIPPED]++;
    if (start >= length || start == stop) return zero(c, out, stop - start);
    if (smaller(a->length, b->length) <= c->options.middle_cutoff ||
        (start == 0 && stop >= length)) {
        if (c->options.decode_window && smaller(a->length, b->length) > 8) {
            f3_packed(c, out, a, b, start, stop);
        } else if ((product = f3_temp(c, 1)) && !f3_multiply(c, product, a, b)) {
            f3_slice(c, out, product, start, stop - start, 0);
        }
        goto done;
    }
    half = (larger(a->length, b->length) + 1) / 2;
    if (!(al = f3_temp(c, 1)) || !(bl = f3_temp(c, 1))) goto done;
    if (f3_slice(c, al, a, 0, smaller(half, a->length), 0) ||
        f3_slice(c, bl, b, 0, smaller(half, b->length), 0)) goto done;
    if (c->options.prune_clipped && stop <= half) {
        clipped(c, out, al, bl, start, stop);
        goto done;
    }
    if (!(ah = f3_temp(c, 1)) || !(bh = f3_temp(c, 1)) ||
        !(am = f3_temp(c, 1)) || !(bm = f3_temp(c, 1)) ||
        !(low = f3_temp(c, 1)) || !(high = f3_temp(c, 1)) || !(mid = f3_temp(c, 1))) goto done;
    if (f3_slice(c, ah, a, half, a->length > half ? a->length - half : 1, 0) ||
        f3_slice(c, bh, b, half, b->length > half ? b->length - half : 1, 0)) goto done;
    needs_middle = !c->options.prune_clipped || (stop > half &&
        start < half + larger(al->length, ah->length) + larger(bl->length, bh->length) - 1);
    if (needs_middle && (add_parts(c, am, al, ah, 1) || add_parts(c, bm, bl, bh, 1))) goto done;
    if (clipped_piece(c, low, al, bl, start, stop, 0, half, &offsets[0]) ||
        clipped_piece(c, high, ah, bh, start, stop, half, 2 * half, &offsets[1])) goto done;
    offsets[2] = 0;
    if (needs_middle) {
        if (clipped_piece(c, mid, am, bm, start, stop, half, half, &offsets[2])) goto done;
    } else if (zero(c, mid, 0)) goto done;
    offsets[3] = offsets[0]; offsets[4] = offsets[1];
    parts[0] = low; parts[1] = high; parts[2] = mid; parts[3] = low; parts[4] = high;
    shifts[0] = 0; shifts[1] = 2 * half; shifts[2] = shifts[3] = shifts[4] = half;
    if (zero(c, out, stop - start)) goto done;
    if (c->options.prune_clipped) {
        for (j = 0; j < 5; j++) {
            begin = offsets[j] + shifts[j];
            lo = larger(start, begin); hi = smaller(stop, begin + parts[j]->length);
            for (i = lo; i < hi; i++) {
                if (signs[j] > 0) mpz_add(out->v[i - start], out->v[i - start], parts[j]->v[i - begin]);
                else mpz_sub(out->v[i - start], out->v[i - start], parts[j]->v[i - begin]);
            }
        }
    } else {
        for (i = start; i < stop; i++) for (j = 0; j < 5; j++) {
            begin = offsets[j] + shifts[j];
            if (i < begin || i - begin >= parts[j]->length) continue;
            if (signs[j] > 0) mpz_add(out->v[i - start], out->v[i - start], parts[j]->v[i - begin]);
            else mpz_sub(out->v[i - start], out->v[i - start], parts[j]->v[i - begin]);
        }
    }
    for (i = 0; i < out->length; i++) mpz_mod(out->v[i], out->v[i], c->n);
done:
    c->scratch.used = mark;
    return c->error;
}

/* Newton iteration g <- g*(2-a*g) doubles the valid prefix of the
 * reciprocal. Unit constant coefficient one permits the iteration
 * over Z/nZ even when n is composite. */
static int f3_inverse_body(f3_context *c, f3_poly *out, const f3_poly *a, size_t length)
{
    size_t mark = c->scratch.used, precision = 1, previous, count, i, size;
    unsigned targets[32], target_count = 0, target;
    f3_poly *inverse, *part, *error, *correction, *product, *following;
    if (f3_check(c)) return c->error;
    if (!a->length || mpz_cmp_ui(a->v[0], 1) || !length || length > 16385)
        return c->error = F3_INVALID;
    c->counts[C_INVERSE]++;
    if (!(inverse = f3_temp(c, 1)) || !(part = f3_temp(c, 1)) ||
        !(error = f3_temp(c, 1)) || !(correction = f3_temp(c, 1)) ||
        !(product = f3_temp(c, 1)) || !(following = f3_temp(c, 1))) goto done;
    mpz_set_ui(inverse->v[0], 1);
    if (c->options.target_inverse) {
        for (target = (unsigned)length; target > 1; target = (target + 1) / 2) targets[target_count++] = target;
    }
    while (precision < length) {
        previous = precision;
        precision = target_count ? targets[--target_count] : smaller(2 * precision, length);
        if (c->options.products ||
            (c->options.decode_window && f3_direct_slots(c))) {
            /* At the previous precision, a*g is already 1. Compute only
             * the new terms of g by multiplying its low coefficients by
             * the high part of 1 - a*g. The known prefix stays in place. */
            count = precision - previous;
            size = a->length > 1 ? smaller(a->length - 1, precision - 1) : 1;
            if (f3_slice(c, part, a, 1, size, 0) ||
                f3_window(c, error, part, inverse, previous - 1, precision - 1) ||
                f3_slice(c, part, inverse, 0, count, 0) ||
                f3_window(c, correction, part, error, 0, count) || f3_resize(c, inverse, precision)) goto done;
            for (i = 0; i < count; i++) {
                mpz_neg(inverse->v[previous + i], correction->v[i]);
                mpz_mod(inverse->v[previous + i], inverse->v[previous + i], c->n);
            }
        } else {
            if (f3_slice(c, part, a, 0, smaller(a->length, precision), 0)) goto done;
            if (c->options.decode_window) f3_window(c, product, part, inverse, 0, precision);
            else f3_multiply(c, product, part, inverse);
            if (c->error || f3_slice(c, correction, product, 0, precision, 0)) goto done;
            for (i = 0; i < precision; i++) {
                mpz_neg(correction->v[i], correction->v[i]);
                if (i == 0) mpz_add_ui(correction->v[i], correction->v[i], 2);
                mpz_mod(correction->v[i], correction->v[i], c->n);
            }
            if (c->options.decode_window) f3_window(c, following, inverse, correction, 0, precision);
            else f3_multiply(c, following, inverse, correction);
            if (c->error || f3_slice(c, inverse, following, 0, precision, 0)) goto done;
        }
    }
    f3_copy(c, out, inverse);
done:
    c->scratch.used = mark;
    return c->error;
}

/* Reverse the monic divisor and dividend to compute a quotient prefix
 * using a truncated reciprocal. Multiplying back only the required
 * low window yields the remainder without general inversions. */
static int f3_remainder_body(f3_context *c, f3_poly *out, const f3_poly *a,
                  const f3_poly *monic, const f3_poly *inverse)
{
    size_t mark = c->scratch.used, degree, count, k, j;
    f3_poly *work, *lead, *reverse, *reciprocal, *quotient, *product;
    if (f3_check(c)) return c->error;
    if (!a->length || !monic->length || mpz_cmp_ui(monic->v[monic->length - 1], 1))
        return c->error = F3_INVALID;
    c->counts[C_REMAINDER]++;
    degree = monic->length - 1;
    if (!degree) return zero(c, out, 1);
    if (a->length < monic->length) return f3_copy(c, out, a);
    count = a->length - degree;
    if (!(work = f3_temp(c, 1)) || !(lead = f3_temp(c, 1))) goto done;
    if (c->options.small_kernels && count == 1 && mpz_cmp_ui(a->v[a->length - 1], 1) == 0) {
        if (f3_resize(c, out, degree)) goto done;
        for (j = 0; j < degree; j++) {
            mpz_sub(out->v[j], a->v[j], monic->v[j]);
            mpz_mod(out->v[j], out->v[j], c->n);
        }
    } else if (c->options.small_kernels && degree == 1) {
        if (f3_resize(c, out, 1)) goto done;
        mpz_neg(lead->v[0], monic->v[0]);
        mpz_set(out->v[0], a->v[a->length - 1]);
        for (k = a->length - 1; k > 0; k--) {
            if (f3_check(c)) goto done;
            mpz_mul(out->v[0], out->v[0], lead->v[0]);
            mpz_add(out->v[0], out->v[0], a->v[k - 1]);
            mpz_mod(out->v[0], out->v[0], c->n);
        }
    } else if (smaller(count, degree) <= 8) {
        if (f3_copy(c, work, a)) goto done;
        for (k = count; k > 0; k--) {
            if (f3_check(c)) goto done;
            mpz_set(lead->v[0], work->v[k - 1 + degree]);
            for (j = 0; j < degree; j++) {
                mpz_submul(work->v[k - 1 + j], lead->v[0], monic->v[j]);
                mpz_mod(work->v[k - 1 + j], work->v[k - 1 + j], c->n);
            }
        }
        f3_slice(c, out, work, 0, degree, 0);
    } else {
        if (!(reverse = f3_temp(c, 1)) || !(reciprocal = f3_temp(c, 1)) ||
            !(quotient = f3_temp(c, 1)) || !(product = f3_temp(c, 1))) goto done;
        if (!inverse) {
            if (f3_slice(c, reverse, monic, 0, monic->length, 1) ||
                f3_inverse(c, reciprocal, reverse, count)) goto done;
            inverse = reciprocal;
        }
        if (inverse->length < count) { c->error = F3_INVALID; goto done; }
        if (f3_slice(c, reverse, a, a->length - count, count, 1) ||
            f3_slice(c, work, inverse, 0, count, 0)) goto done;
        if (c->options.products || c->options.decode_window) f3_window(c, product, reverse, work, 0, count);
        else f3_multiply(c, product, reverse, work);
        if (c->error || f3_slice(c, quotient, product, 0, count, 1)) goto done;
        if (c->options.products || c->options.decode_window) f3_window(c, product, quotient, monic, 0, degree);
        else f3_multiply(c, product, quotient, monic);
        if (c->error || f3_resize(c, out, degree)) goto done;
        for (j = 0; j < degree; j++) {
            mpz_set(out->v[j], a->v[j]);
            if (j < product->length) mpz_sub(out->v[j], out->v[j], product->v[j]);
            mpz_mod(out->v[j], out->v[j], c->n);
        }
    }
    f3_trim(out);
done:
    c->scratch.used = mark;
    return c->error;
}

int f3_multiply(f3_context *c, f3_poly *out,
                 const f3_poly *a, const f3_poly *b)
{
    unsigned trace = c->observed ? f3_trace_enter(c, P_ARITHMETIC) : 0;
    int status = f3_multiply_body(c, out, a, b);
    f3_trace_leave(c, trace);
    return c->error ? c->error : status;
}

int f3_monic(f3_context *c, f3_poly *out,
              const f3_poly *a, const f3_poly *b)
{
    unsigned trace = c->observed ? f3_trace_enter(c, P_ARITHMETIC) : 0;
    int status = f3_monic_body(c, out, a, b);
    f3_trace_leave(c, trace);
    return c->error ? c->error : status;
}

int f3_window(f3_context *c, f3_poly *out, const f3_poly *a,
               const f3_poly *b, size_t start, size_t stop)
{
    unsigned trace = c->observed ? f3_trace_enter(c, P_ARITHMETIC) : 0;
    int status = f3_window_body(c, out, a, b, start, stop);
    f3_trace_leave(c, trace);
    return c->error ? c->error : status;
}

int f3_inverse(f3_context *c, f3_poly *out, const f3_poly *a, size_t length)
{
    unsigned trace = c->observed ? f3_trace_enter(c, P_ARITHMETIC) : 0;
    int status = f3_inverse_body(c, out, a, length);
    f3_trace_leave(c, trace);
    return c->error ? c->error : status;
}

int f3_remainder(f3_context *c, f3_poly *out, const f3_poly *a,
                  const f3_poly *monic, const f3_poly *inverse)
{
    unsigned trace = c->observed ? f3_trace_enter(c, P_ARITHMETIC) : 0;
    int status = f3_remainder_body(c, out, a, monic, inverse);
    f3_trace_leave(c, trace);
    return c->error ? c->error : status;
}
