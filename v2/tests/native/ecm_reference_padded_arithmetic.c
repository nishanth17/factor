/* Verify the actual redundant representative, including translated-point ranges. */
#include "prac_residue.h"

#include <assert.h>
#include <stdio.h>

static ref_residue words(mpz_srcptr value)
{
    ref_residue out = {0};
    mpz_export(out.limb, NULL, -1, sizeof(mp_limb_t), 0, 0, value);
    return out;
}

static void expected_product(mpz_ptr out, mpz_srcptr a, mpz_srcptr b,
                             mpz_srcptr negative_inverse, mpz_srcptr n,
                             mp_bitcnt_t shift, mpz_ptr correction)
{
    mpz_mul(out, a, b);
    mpz_mul(correction, out, negative_inverse);
    mpz_fdiv_r_2exp(correction, correction, shift);
    mpz_addmul(out, correction, n);
    assert(mpz_divisible_2exp_p(out, shift));
    mpz_fdiv_q_2exp(out, out, shift);
}

static void check_canonical(mpz_srcptr a, mpz_srcptr b, mpz_srcptr n,
                            mpz_srcptr raw, const ref_modulus *ctx, mpz_ptr expected)
{
    mpz_mod(expected, raw, n);
    ref_residue left = words(a), right = words(b), want = words(expected), out;
    ref_mul(&out, &left, &right, ctx);
    assert(mpn_cmp(out.limb, want.limb, ctx->size) == 0);
    ref_mul(&left, &left, &right, ctx);
    assert(mpn_cmp(left.limb, want.limb, ctx->size) == 0);
    left = words(a);
    ref_mul(&right, &left, &right, ctx);
    assert(mpn_cmp(right.limb, want.limb, ctx->size) == 0);
}

int main(void)
{
    gmp_randstate_t rng;
    gmp_randinit_mt(rng);
    gmp_randseed_ui(rng, 70531931);
    mpz_t n, a, b, alpha, beta, twice_n, radix, negative_inverse, raw, correction, reduced;
    mpz_inits(n, a, b, alpha, beta, twice_n, radix, negative_inverse, raw, correction, reduced, NULL);
    size_t checked = 0;
    for (unsigned bits = 251; bits <= 258; ++bits) {
        for (unsigned shape = 0; shape < 3; ++shape) {
            if (shape == 0) {
                mpz_set_ui(n, 0);
                mpz_setbit(n, bits);
                mpz_sub_ui(n, n, 1);
            } else {
                mpz_urandomb(n, rng, bits);
                mpz_setbit(n, bits - 1);
                mpz_setbit(n, 0);
            }
            const bool padded = bits >= 253 && bits <= 256;
            ref_modulus ctx;
            assert(ref_point_modulus_init(&ctx, n) && ctx.prac_headroom);
            assert(ctx.size == (bits <= 252 ? 4 : 5));
            if (padded) assert(ctx.n.limb[4] == 0);

            mp_bitcnt_t shift = 64 * (mp_bitcnt_t)ctx.size;
            mpz_set_ui(radix, 0);
            mpz_setbit(radix, shift);
            assert(mpz_invert(negative_inverse, n, radix));
            mpz_neg(negative_inverse, negative_inverse);
            mpz_mul_ui(twice_n, n, 2);
            mpz_mul_ui(alpha, n, padded && shape == 1 ? 8 : 4);
            mpz_mul_ui(beta, n, padded && shape == 1 ? 6 : 4);

            for (unsigned i = 0; i < 256; ++i) {
                mpz_urandomm(a, rng, alpha);
                mpz_urandomm(b, rng, beta);
                if (i == 0) {
                    mpz_sub_ui(a, alpha, 1);
                    mpz_sub_ui(b, beta, 1);
                } else if (i == 1) {
                    mpz_set_ui(a, 0);
                    mpz_set(b, n);
                }

                expected_product(raw, a, b, negative_inverse, n, shift, correction);
                assert(mpz_cmp(raw, twice_n) < 0);
                ref_residue left = words(a), right = words(b), expected = words(raw), got;
                prac_mul(&got, &left, &right, &ctx, true);
                assert(mpn_cmp(got.limb, expected.limb, ctx.size) == 0);
                prac_mul(&left, &left, &right, &ctx, true);
                assert(mpn_cmp(left.limb, expected.limb, ctx.size) == 0);
                left = words(a);
                prac_mul(&right, &left, &right, &ctx, true);
                assert(mpn_cmp(right.limb, expected.limb, ctx.size) == 0);

                expected_product(raw, a, a, negative_inverse, n, shift, correction);
                assert(mpz_cmp(raw, twice_n) < 0);
                expected = words(raw);
                prac_square(&left, &left, &ctx, true);
                assert(mpn_cmp(left.limb, expected.limb, ctx.size) == 0);
                mpz_mod(a, a, n);
                mpz_mod(b, b, n);
                expected_product(raw, a, b, negative_inverse, n, shift, correction);
                check_canonical(a, b, n, raw, &ctx, reduced);
                expected_product(raw, a, a, negative_inverse, n, shift, correction);
                mpz_mod(reduced, raw, n);
                expected = words(reduced);
                left = words(a);
                ref_square(&left, &left, &ctx);
                assert(mpn_cmp(left.limb, expected.limb, ctx.size) == 0);
                ++checked;
            }
        }
    }
    /* For N = 2^256 - 1, this product's raw quotient is N + 1. The
     * final borrow test must include the extra accumulator word. */
    mpz_set_ui(n, 0);
    mpz_setbit(n, 256);
    mpz_sub_ui(n, n, 1);
    mpz_sub_ui(a, n, 1);
    mpz_set_ui(b, 0);
    mpz_setbit(b, 64);
    mpz_sub(b, n, b);
    ref_modulus padded;
    assert(ref_point_modulus_init(&padded, n) && padded.size == 5);
    mpz_set_ui(radix, 0);
    mpz_setbit(radix, 320);
    assert(mpz_invert(negative_inverse, n, radix));
    mpz_neg(negative_inverse, negative_inverse);
    expected_product(raw, a, b, negative_inverse, n, 320, correction);
    mpz_add_ui(reduced, n, 1);
    assert(mpz_cmp(raw, reduced) == 0);
    check_canonical(a, b, n, raw, &padded, reduced);

    /* A product equal to N exercises equality in that subtraction. */
    mpz_set_ui(a, 3);
    mpz_divexact_ui(b, n, 3);
    expected_product(raw, a, b, negative_inverse, n, 320, correction);
    assert(mpz_cmp(raw, n) == 0);
    check_canonical(a, b, n, raw, &padded, reduced);

    printf("%zu exact redundant and canonical tuples with carry guards\n", checked);
    mpz_clears(n, a, b, alpha, beta, twice_n, radix, negative_inverse, raw, correction, reduced, NULL);
    gmp_randclear(rng);
    return 0;
}
