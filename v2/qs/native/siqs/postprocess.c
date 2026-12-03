#include "internal.h"
#include "../matrix.h"
#include <stdlib.h>
#include <string.h>

static int stopped(const void *arg) {
    const nqs_context *ctx = arg;
    return atomic_load_explicit(&ctx->stop, memory_order_relaxed);
}

static uint64_t clock_hook(const void *arg) { (void)arg; return nqs_clock(); }

/* A GF(2) dependency makes every exponent even. Reconstruct the two
 * squares from the original exact relations, then try both GCD signs
 * to extract a proper divisor. */
int nqs_extract(nqs_context *ctx, const uint64_t *mask, uint32_t words) {
    mpz_t x, y, power, check, difference;
    mpz_inits(x, y, power, check, difference, NULL);
    mpz_set_ui(x, 1); mpz_set_ui(y, 1);
    memset(ctx->exponents, 0, ctx->base.count * sizeof(uint32_t));
    uint32_t sign = 0, selected = 0;
    int result = 0;
    for (uint32_t word = 0; word < words; ++word) {
        uint64_t bits = mask[word];
        while (bits) {
            uint32_t index = 64 * word + (uint32_t)__builtin_ctzll(bits);
            bits &= bits - 1;
            if (index >= ctx->row_count) goto invalid;
            nqs_row *row = ctx->rows + index;
            ++selected; sign ^= row->sign;
            mpz_mul(x, x, row->u); mpz_mod(x, x, ctx->n);
            mpz_mul(y, y, row->square); mpz_mod(y, y, ctx->n);
            for (uint32_t j = 0; j < row->count; ++j) {
                uint32_t i = row->factors[j].index, e = row->factors[j].exponent;
                if (ctx->exponents[i] > UINT32_MAX - e) goto invalid;
                ctx->exponents[i] += e;
            }
        }
        if (stopped(ctx)) goto done;
    }
    /* This is an independent kernel check against the original sparse
     * relations, not merely trust in the elimination kernel's zero row. */
    if (!selected || sign) goto invalid;
    for (uint32_t i = 0; i < ctx->base.count; ++i) {
        if (ctx->exponents[i] & 1) goto invalid;
        if (!ctx->exponents[i]) continue;
        mpz_set_ui(power, ctx->base.prime[i]);
        mpz_powm_ui(power, power, ctx->exponents[i] / 2, ctx->n);
        mpz_mul(y, y, power); mpz_mod(y, y, ctx->n);
    }
    mpz_mul(check, x, x); mpz_mul(difference, y, y);
    mpz_sub(check, check, difference);
    if (!mpz_divisible_p(check, ctx->n)) goto invalid;
    for (uint32_t plus = 0; plus < 2; ++plus) {
        if (plus) mpz_add(difference, x, y);
        else mpz_sub(difference, x, y);
        mpz_gcd(check, difference, ctx->n);
        if (mpz_cmp_ui(check, 1) > 0 && mpz_cmp(check, ctx->n) < 0
            && mpz_divisible_p(ctx->n, check)) {
            mpz_set(ctx->factor, check);
            result = 1;
            goto done;
        }
    }
    goto done;
invalid:
    atomic_fetch_add_explicit(&ctx->counts.verification_failures, 1, memory_order_relaxed);
    nqs_fail(ctx, "matrix dependency or square extraction failed exact verification");
done:
    mpz_clears(x, y, power, check, difference, NULL);
    return result;
}

int nqs_postprocess_dense(nqs_context *ctx) {
    if (!ctx->row_count) return 0;
    uint32_t columns = ctx->base.count + 1;
    uint32_t rw = (columns + 63) / 64, mw = (ctx->row_count + 63) / 64;
    matrix_hooks hooks = {ctx, stopped, clock_hook};
    matrix_context *matrix = matrix_create(&hooks, ctx->row_count, columns,
                                    ctx->row_count, 1, -1);
    if (!matrix) { nqs_fail(ctx, "native matrix allocation failed"); return 0; }
    uint32_t tile = 65536 / (rw + mw);
    if (tile > 64) tile = 64;
    uint64_t *rows = calloc((size_t)tile * rw, sizeof(uint64_t));
    uint64_t *masks = calloc((size_t)tile * mw, sizeof(uint64_t));
    int result = 0;
    if (!rows || !masks) goto invalid;
    for (uint32_t first = 0; first < ctx->row_count; first += tile) {
        uint32_t count = ctx->row_count - first < tile ? ctx->row_count - first : tile;
        memset(rows, 0, (size_t)count * rw * sizeof(uint64_t));
        memset(masks, 0, (size_t)count * mw * sizeof(uint64_t));
        for (uint32_t j = 0; j < count; ++j) {
            nqs_row *r = ctx->rows + first + j;
            rows[(size_t)j * rw] = r->sign;
            for (uint32_t k = 0; k < r->count; ++k) {
                uint32_t bit = r->factors[k].index + 1;
                if (r->factors[k].exponent & 1)
                    rows[(size_t)j * rw + bit / 64] ^= UINT64_C(1) << (bit % 64);
            }
            masks[(size_t)j * mw + (first + j) / 64] = UINT64_C(1) << ((first + j) % 64);
        }
        if (matrix_register(matrix, first, count, rows, masks)) goto invalid;
        if (stopped(ctx)) goto done;
    }
    if (matrix_restore_begin(matrix, 0, 0, 0, 0, 0, 0)
        || matrix_restore_finish(matrix, NULL, NULL)) goto invalid;
    while (!stopped(ctx)) {
        int code = matrix_step(matrix, 1000000);
        if (code == 3) goto invalid;
        if (code == 2) goto done;
        const matrix_progress *info = matrix_info(matrix);
        if (info->waiting) {
            result = nqs_extract(ctx, matrix_masks(matrix) + (size_t)info->next_row * mw, mw);
            if (result || stopped(ctx)) goto done;
            if (matrix_accept_dependency(matrix)) goto invalid;
        }
        if (code == 0) break;
    }
    goto done;
invalid:
    nqs_fail(ctx, "native matrix registration/execution failed");
done:
    free(rows); free(masks); matrix_destroy(matrix);
    return result;
}

int nqs_postprocess(nqs_context *ctx) {
#if NQS_MATRIX_LANCZOS
    if (nqs_postprocess_lanczos(ctx)) return 1;
    if (stopped(ctx)) return 0;
#endif
#if NQS_MATRIX_CACHE
    if (nqs_cached_matrix_eligible(ctx)) return nqs_postprocess_cached(ctx);
#endif
    return nqs_postprocess_dense(ctx);
}

int nqs_debug_postprocess_replay(nqs_context *ctx, uint32_t cached) {
    if (!ctx || cached > 1
        || !atomic_load_explicit(&ctx->finished, memory_order_acquire)
        || stopped(ctx) || mpz_cmp_ui(ctx->factor, 1) <= 0
        || (cached && !nqs_cached_matrix_eligible(ctx))) return 0;
    /* Diagnostic only, under an external finite run controller. Original
     * rows remain immutable; each kernel owns fresh scratch. Keep all actual
     * diagnostic counters/charges, and restore the original factor value. */
    mpz_t original;
    mpz_init_set(original, ctx->factor);
    int result = cached ? nqs_postprocess_cached(ctx) : nqs_postprocess_dense(ctx);
    int same = mpz_cmp(original, ctx->factor) == 0;
    int alternate = NQS_MATRIX_LANCZOS && result && mpz_cmp_ui(ctx->factor, 1) > 0
                    && mpz_cmp(ctx->factor, ctx->n) < 0
                    && mpz_divisible_p(ctx->n, ctx->factor);
    mpz_swap(original, ctx->factor); mpz_clear(original);
    if (!result || stopped(ctx)) return 0;
    return same ? 1 : alternate ? 2 : 0;
}
