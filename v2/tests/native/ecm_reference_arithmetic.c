#include <assert.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>

#include "../../ecm/reference_native/chain.h"
#include "../../ecm/reference_native/curve.h"
#include "../../ecm/reference_native/plan.h"
#include "../../ecm/reference_native/point.h"
#include "../../ecm/reference_native/residue.h"
#include "../../ecm/reference_native/team.h"
#include "../../ecm/reference_native/transport.h"

#ifdef REF_ARM64_PRAC
#include "../../ecm/reference_native/reduction.h"

void ref_prac_mul6_arm64(mp_limb_t *, const mp_limb_t *, const mp_limb_t *,
                         const mp_limb_t *, mp_limb_t);

static void test_prac_first_row(void)
{
    enum { limbs = 6 };
    mpz_t n, limit;
    mpz_inits(n, limit, NULL);
    mpz_setbit(n, 64 * limbs - 4);
    mpz_sub_ui(n, n, 1);
    mpz_mul_ui(limit, n, 4);
    mpz_sub_ui(limit, limit, 1);

    ref_modulus mod;
    assert(ref_modulus_init(&mod, n) && mod.size == limbs && mod.prac_headroom);
    ref_residue dense = {0}, zero_digit, result;
    mpz_export(dense.limb, NULL, -1, sizeof(mp_limb_t), 0, 0, limit);
    zero_digit = dense;
    /* The first digit can vanish with nonzero upper words, or carry
     * into the reduction when it comes from a dense operand. */
    zero_digit.limb[0] = 0;
    const ref_residue *right[] = {&zero_digit, &dense};
    for (size_t i = 0; i < sizeof(right) / sizeof(*right); ++i) {
        const ref_residue *b = right[i];
        mp_limb_t expected[2 * limbs + 1] = {0};
        mpn_mul_n(expected, dense.limb, b->limb, limbs);
        ref_reduce_product(expected, &mod);

        result = *b;
        ref_prac_mul6_arm64(result.limb, dense.limb, result.limb,
                            mod.n.limb, mod.negative_inverse);
        assert(mpn_cmp(result.limb, expected + limbs, limbs) == 0);
        result = dense;
        if (b == &dense) b = &result;
        ref_prac_mul6_arm64(result.limb, result.limb, b->limb,
                            mod.n.limb, mod.negative_inverse);
        assert(mpn_cmp(result.limb, expected + limbs, limbs) == 0);
    }
    mpz_clears(n, limit, NULL);
}
#endif

static void check_residue(mpz_ptr expected, mpz_ptr result, mpz_srcptr n,
                          const ref_residue *x, const ref_modulus *mod)
{
    mpz_mod(expected, expected, n);
    ref_decode(result, x, mod);
    assert(mpz_cmp(expected, result) == 0);
    assert(mpn_cmp(x->limb, mod->n.limb, mod->size) < 0);
}

static void test_residues(void)
{
    mpz_t n, a, b, expected, result, base, inverse;
    mpz_inits(n, a, b, expected, result, base, inverse, NULL);
    mpz_setbit(base, GMP_NUMB_BITS);
    gmp_randstate_t rng;
    gmp_randinit_default(rng);
    gmp_randseed_ui(rng, 77291);
    ref_modulus mod;

    for (unsigned bits = 1024; bits >= 2; --bits) {
        mpz_urandomb(n, rng, bits);
        mpz_setbit(n, bits - 1);
        mpz_setbit(n, 0);
        if (bits % 64 == 0) {
            /* Exercise the carry limb when N is only one below R. */
            mpz_set_ui(n, 0);
            mpz_setbit(n, bits);
            mpz_sub_ui(n, n, 1);
        }
        assert(ref_modulus_init(&mod, n));
        assert(mpz_invert(inverse, base, n));
        assert(mod.n.limb[0] * mod.negative_inverse == (mp_limb_t)-1);
        assert(!ref_encode(&mod.one, n, &mod));

        for (unsigned rep = 0; rep < 16; ++rep) {
            mpz_urandomm(a, rng, n);
            mpz_urandomm(b, rng, n);
            if (rep == 0) {
                mpz_sub_ui(a, n, 1);
                mpz_set(b, a);
            } else if (rep == 1) {
                mpz_set_ui(a, 0);
            }
            ref_residue x, y, output;
            assert(ref_encode(&x, a, &mod));
            assert(ref_encode(&y, b, &mod));

            mpz_add(expected, a, b);
            ref_add(&output, &x, &y, &mod);
            check_residue(expected, result, n, &output, &mod);
            mpz_sub(expected, a, b);
            ref_sub(&output, &x, &y, &mod);
            check_residue(expected, result, n, &output, &mod);
            mpz_mul(expected, a, b);
            ref_mul(&y, &x, &y, &mod);
            check_residue(expected, result, n, &y, &mod);
            mp_limb_t numerator = rep ? mpz_get_ui(b) : (mp_limb_t)-1;
            mpz_mul_ui(expected, a, numerator);
            mpz_mul(expected, expected, inverse);
            ref_mul_dyadic(&output, &x, numerator, &mod);
            check_residue(expected, result, n, &output, &mod);
            mpz_mul(expected, a, a);
            ref_square(&x, &x, &mod);
            check_residue(expected, result, n, &x, &mod);
        }
    }
    mpz_set_ui(n, 42);
    assert(!ref_modulus_init(&mod, n));
    mpz_clears(n, a, b, expected, result, base, inverse, NULL);
    gmp_randclear(rng);
}

static void test_point_radix(void)
{
    mpz_t n, operand, actual;
    mpz_inits(n, operand, actual, NULL);
    for (unsigned bits = 252; bits <= 257; ++bits) {
        mpz_set_ui(n, 0);
        mpz_setbit(n, bits);
        mpz_sub_ui(n, n, 1);
        ref_modulus regular, point;
        assert(ref_modulus_init(&regular, n));
        assert(regular.size == (mp_size_t)((bits + 63) / 64));
        assert(ref_point_modulus_init(&point, n));
        mp_size_t width = regular.size;
        bool headroom = regular.prac_headroom;
#ifdef REF_PADDED_POINT_RADIX
        if (bits >= 253 && bits <= 256) {
            width = 5;
            headroom = true;
            assert(point.n.limb[4] == 0);
        }
#endif
        assert(point.size == width && point.prac_headroom == headroom);
        mpz_sub_ui(operand, n, 1);
        ref_residue value;
        assert(ref_encode(&value, operand, &point));
        ref_square(&value, &value, &point);
        ref_decode(actual, &value, &point);
        assert(mpz_cmp_ui(actual, 1) == 0);
    }
    mpz_clears(n, operand, actual, NULL);
}

#ifdef FACTOR_REFERENCE_ECM_SHORT4_H
static void test_short_point_radix(void)
{
    mpz_t n, a, b, expected, actual;
    mpz_inits(n, a, b, expected, actual, NULL);
    gmp_randstate_t rng;
    gmp_randinit_default(rng);
    gmp_randseed_ui(rng, 103789);

    /* Compare decoded results in the two radix domains, including the
     * two boundaries where the point and ordinary widths diverge. */
    for (unsigned bits = 127; bits <= 194; ++bits) {
        mpz_urandomb(n, rng, bits);
        mpz_setbit(n, bits - 1);
        mpz_setbit(n, 0);
        ref_modulus ordinary, point;
        assert(ref_modulus_init(&ordinary, n));
        assert(ref_point_modulus_init(&point, n));
        assert(point.size == (ordinary.size == 3 ? 4 : ordinary.size));
        if (ordinary.size == 3) assert(point.n.limb[3] == 0);

        for (unsigned i = 0; i < 32; ++i) {
            mpz_urandomm(a, rng, n);
            mpz_urandomm(b, rng, n);
            ref_residue x, y;
            assert(ref_encode(&x, a, &point) && ref_encode(&y, b, &point));
            ref_mul(&y, &x, &y, &point);
            mpz_mul(expected, a, b);
            check_residue(expected, actual, n, &y, &point);
            ref_square(&x, &x, &point);
            mpz_mul(expected, a, a);
            check_residue(expected, actual, n, &x, &point);
        }
    }
    mpz_clears(n, a, b, expected, actual, NULL);
    gmp_randclear(rng);
}
#endif

static bool independent_prime(uint32_t n)
{
    for (uint32_t divisor = 2; divisor <= n / divisor; ++divisor) {
        if (n % divisor == 0) {
            return false;
        }
    }
    return n >= 2;
}

static void test_last_ladder_bit(void)
{
    mpz_t n, value;
    mpz_inits(n, value, NULL);
    /* 101 divides Z. Check the actual projective residues even when an
     * affine comparison would require inverting a nonunit. */
    mpz_ui_pow_ui(n, 2, 260);
    mpz_add_ui(n, n, 31);
    mpz_mul_ui(n, n, 101);
    ref_modulus mod;
    assert(ref_modulus_init(&mod, n));
    ref_point p = {0};
    ref_a24 a24 = {0};
    mpz_set_ui(value, 3);
    assert(ref_encode(&p.x, value, &mod));
    mpz_set_ui(value, 101);
    assert(ref_encode(&p.z, value, &mod));
    mpz_set_ui(value, 42);
    assert(ref_encode(&a24.encoded, value, &mod));

    const uint32_t scalars[] = {2, 3, 4, 5, 6, 7, 101, 102,
                                UINT32_C(0x80000000), UINT32_MAX};
    for (size_t i = 0; i < sizeof(scalars) / sizeof(*scalars); ++i) {
        uint32_t scalar = scalars[i];
        ref_point lower = p, upper;
        ref_double(&upper, &p, &a24, &mod);
        uint32_t mask = 1u << (30u - (unsigned)__builtin_clz(scalar));
        for (; mask; mask >>= 1) {
            if (scalar & mask) {
                ref_difference_add(&lower, &lower, &upper, &p, &mod);
                ref_double(&upper, &upper, &a24, &mod);
            } else {
                ref_difference_add(&upper, &lower, &upper, &p, &mod);
                ref_double(&lower, &lower, &a24, &mod);
            }
        }

        ref_point actual = p;
        ref_multiply(&actual, &actual, scalar, &a24, &mod);
        assert(mpn_cmp(actual.x.limb, lower.x.limb, mod.size) == 0);
        assert(mpn_cmp(actual.z.limb, lower.z.limb, mod.size) == 0);
    }
    mpz_clears(n, value, NULL);
}

static void test_prac_programs(void)
{
    mpz_t n, value;
    mpz_inits(n, value, NULL);
    const unsigned widths[] = {61, 127, 521};
    unsigned seen = 0;
    for (size_t i = 0; i < sizeof(widths) / sizeof(*widths); ++i) {
        mpz_ui_pow_ui(n, 2, widths[i]);
        mpz_sub_ui(n, n, 1);
        ref_modulus mod;
        assert(ref_modulus_init(&mod, n));
        ref_point base = {.z = mod.one};
        ref_a24 a24 = {0};
        mpz_set_ui(value, 3);
        assert(ref_encode(&base.x, value, &mod));
        mpz_set_ui(value, 42);
        assert(ref_encode(&a24.encoded, value, &mod));

        for (uint32_t j = 1; j <= 512; ++j) {
            uint32_t scalar = ((j & 1) ? 2 * j : UINT32_C(2654435761) * j) | 1;
            unsigned char program[REF_PRAC_MAX];
            unsigned length = ref_prac_compile(scalar, 0, program);
            if (!length) {
                continue;
            }
            for (unsigned k = 0; k < length; ++k) {
                seen |= 1u << (program[k] & ~REF_PRAC_REVERSE);
            }

            ref_point expected, actual = base;
            ref_multiply(&expected, &base, scalar, &a24, &mod);
            assert(ref_prac_multiply(&actual, &actual, program, length, &a24, &mod));
            assert(!mpn_zero_p(expected.z.limb, mod.size));
            assert(!mpn_zero_p(actual.z.limb, mod.size));
            ref_mul(&expected.x, &expected.x, &actual.z, &mod);
            ref_mul(&actual.x, &actual.x, &expected.z, &mod);
            assert(mpn_cmp(expected.x.limb, actual.x.limb, mod.size) == 0);
        }

        /* A globally exceptional difference leaves the aliased base live. */
        ref_point exceptional = {.z = mod.one};
        unsigned char program[REF_PRAC_MAX];
        unsigned char generic[REF_PRAC_MAX];
        unsigned length = ref_prac_compile(1009, 1009, program);
        assert(ref_prac_compile(1009, 0, generic) == length);
        assert(memcmp(program, generic, length) == 0);
        assert(length);
        assert(!ref_prac_multiply(&exceptional, &exceptional, program, length,
                                  &a24, &mod));
        assert(mpn_zero_p(exceptional.x.limb, mod.size));
        assert(mpn_cmp(exceptional.z.limb, mod.one.limb, mod.size) == 0);
    }
    assert(seen == (1u << (REF_PRAC_DIFF_DOUBLE_B + 1)) - 1);
    mpz_clears(n, value, NULL);
}

static void check_prac_headroom(mpz_srcptr n, unsigned bits, gmp_randstate_t rng)
{
    ref_modulus mod;
    assert(ref_modulus_init(&mod, n));
    unsigned slack = mod.size * GMP_NUMB_BITS - bits;
    assert(mod.prac_headroom == (slack >= 4));
    if (!mod.prac_headroom) return;

    mpz_t temporary;
    mpz_init(temporary);
    ref_modulus canonical_mod = mod;
    canonical_mod.prac_headroom = false;
    for (uint32_t j = 3; j <= 600; ++j) {
        uint32_t scalar = ((j & 1) ? j : 2654435761U * j) | 1;
        unsigned char program[REF_PRAC_MAX];
        unsigned length = ref_prac_compile(scalar, 0, program);
        if (!length) continue;

        ref_point canonical, redundant;
        ref_a24 a24 = {0};
        mpz_urandomm(temporary, rng, n);
        assert(ref_encode(&canonical.x, temporary, &mod));
        mpz_urandomm(temporary, rng, n);
        assert(ref_encode(&canonical.z, temporary, &mod));
        mpz_urandomm(temporary, rng, n);
        assert(ref_encode(&a24.encoded, temporary, &mod));
        redundant = canonical;

        bool success = ref_prac_multiply(&canonical, &canonical, program, length, &a24, &canonical_mod);
        assert(ref_prac_multiply(&redundant, &redundant, program, length, &a24, &mod) == success);
        assert(mpn_cmp(canonical.x.limb, redundant.x.limb, mod.size) == 0);
        assert(mpn_cmp(canonical.z.limb, redundant.z.limb, mod.size) == 0);
    }
    mpz_clear(temporary);
}

static void test_prac_uses_redundant_range_only_with_headroom(void)
{
    /* Cover the paired sum and borrow correction even with only
     * four bits of headroom at each ARM64 width. */
    const unsigned widths[] = {3, 7, 13, 60, 61, 64, 124, 125, 200, 266,
                               333, 1020, 252, 316, 380};
    mpz_t n;
    mpz_init(n);
    gmp_randstate_t rng;
    gmp_randinit_default(rng);
    gmp_randseed_ui(rng, 216384);
    for (size_t i = 0; i < sizeof(widths) / sizeof(*widths); ++i) {
        unsigned bits = widths[i];
        mpz_set_ui(n, 0);
        mpz_setbit(n, bits);
        mpz_sub_ui(n, n, 1);
        check_prac_headroom(n, bits, rng);
    }
    gmp_randclear(rng);
    mpz_clear(n);
}

static void test_prac_retry_is_a_separate_action(void)
{
    ref_plan *plan = ref_plan_create_prac(29, 29, 210, 0, 0, 0);
    ref_batch *batch = ref_batch_create();
    assert(plan && batch);
    mpz_t n;
    mpz_init_set_ui(n, 101 * 137);
    uint64_t sigma = 7;
    assert(ref_batch_begin(batch, plan, n, &sigma, 1) == 0);

    /* Exercise the paid boundary even if a particular curve never hits
     * this exceptional difference at a selected prime power. */
    size_t index = 0;
    while (index < plan->one_count &&
           plan->chain_offsets[index] == plan->chain_offsets[index + 1]) {
        ++index;
    }
    assert(index < plan->one_count);
    batch->phase = REF_ONE;
    batch->position = batch->group_start = index;
    batch->point.z = batch->mod.one;
    ref_progress progress;
    assert(ref_batch_step(batch, 1, 4, &progress) == REF_ECM_MORE);
    assert(batch->phase == REF_ONE_LADDER_RETRY);
    assert(progress.actions == 1 && progress.completed == 0);

    ref_batch_cancel(batch);
    assert(ref_batch_step(batch, 1, 4, &progress) == REF_ECM_CANCELLED);
    assert(progress.actions == 1 && progress.completed == 0);
    ref_batch_destroy(batch);
    ref_plan_destroy(plan);
    mpz_clear(n);
}

static void test_paired_plan(uint32_t wheel)
{
    const uint32_t b1 = 113, b2 = 11003;
    ref_plan *plan = ref_plan_create_paired(b1, b2, wheel);
    assert(plan);
    unsigned char covered[11004] = {0};
    size_t pairs = 0;
    for (size_t i = 0; i < plan->two_count; ++i) {
        uint32_t record = plan->two[i];
        uint32_t prime = ref_continuation_prime(record);
        assert(prime > b1 && prime <= b2);
        assert(!covered[prime]);
        covered[prime] = 1;
        uint32_t center = ref_wheel_center(prime, wheel);
        uint32_t partner = ref_partner(record, center);
        if (partner) {
            assert(partner > prime && partner <= b2);
            assert(!covered[partner]);
            assert(center == ref_wheel_center(partner, wheel));
            covered[partner] = 1;
            ++pairs;
        }
    }
    assert(pairs > 0);
    for (uint32_t p = b1 + 1; p <= b2; ++p) {
        assert(covered[p] == independent_prime(p));
    }
    ref_plan_destroy(plan);
}

static void test_batch(void)
{
    ref_plan *plan = ref_plan_create(11, 47);
    ref_batch *batch = ref_batch_create();
    assert(plan && batch);
    ref_progress progress;
    mpz_t n, result;
    mpz_inits(n, result, NULL);
    assert(mpz_set_str(n, "100000000000000000000000000000000000000000000000000000009201", 10) == 0);

    const uint64_t sigmas[] = {9188888888888ull, 808, 101};
    assert(ref_batch_begin(batch, plan, n, sigmas, 3) == 0);
    assert(ref_batch_step(batch, 1, 4, &progress) == REF_ECM_MORE);
    assert(progress.actions == 1);
    ref_batch_cancel(batch);
    assert(ref_batch_step(batch, 10, 4, &progress) == REF_ECM_CANCELLED);
    assert(progress.actions == 1 && progress.completed == 0);
    assert(ref_batch_factor(batch, result) != 0);

    assert(ref_batch_begin(batch, plan, n, sigmas + 1, 2) == 0);
    ref_status status = REF_ECM_MORE;
    for (unsigned i = 0; status == REF_ECM_MORE && i < 1000; ++i) {
        status = ref_batch_step(batch, 16, 4, &progress);
    }
    assert(status == REF_ECM_FACTOR);
    assert(progress.outcome_curve == 0 && progress.factor_stage == 0);
    assert(ref_batch_factor(batch, result) == 0);
    assert(mpz_cmp_ui(result, 101) == 0);
    mpz_clears(n, result, NULL);
    ref_batch_destroy(batch);
    ref_plan_destroy(plan);
}

static void test_mapped_batch(void)
{
    const uint64_t sigma = 7;
    const unsigned long u = 44, v = 28;
    ref_plan *plan = ref_plan_create(11, 47);
    ref_batch *ordinary = ref_batch_create(), *mapped = ref_batch_create();
    assert(plan && ordinary && mapped);
    mpz_t n, x, z, a24, scratch, factor_a, factor_b;
    mpz_inits(n, x, z, a24, scratch, factor_a, factor_b, NULL);
    mpz_set_ui(n, 137 * 1009);
    mpz_set_ui(x, u * u * u);
    mpz_set_ui(z, v * v * v);
    mpz_set_ui(scratch, 16 * u * u * u * v);
    assert(mpz_invert(a24, scratch, n));
    mpz_mul_ui(a24, a24, (u - v) * (u - v) * (u - v) * (v + 3 * u));
    mpz_neg(a24, a24);
    mpz_mod(a24, a24, n);

    assert(ref_batch_begin(ordinary, plan, n, &sigma, 1) == 0);
    assert(ref_batch_begin_mapped(mapped, plan, n, x, z, a24) == 0);
    ref_progress a, b;
    ref_status left, right;
    do { left = ref_batch_step(ordinary, 32, 5, &a); } while (left == REF_ECM_MORE);
    do { right = ref_batch_step(mapped, 32, 5, &b); } while (right == REF_ECM_MORE);
    assert(left == REF_ECM_FACTOR && right == left);
    assert(ref_batch_factor(ordinary, factor_a) == 0);
    assert(ref_batch_factor(mapped, factor_b) == 0);
    assert(mpz_cmp(factor_a, factor_b) == 0);
    assert(a.factor_stage == b.factor_stage && a.actions == b.actions);

    /* An infinite starting point does not hide a factor in a24-1. */
    const unsigned char record[] = {
        2, 27, 249,  /* N = 137 * 1009 */
        0, 0, 1,    /* X */
        0, 0, 0,    /* Z */
        0, 0, 138,  /* a24 */
    };
    mpz_set_ui(z, 0);
    assert(ref_batch_begin_mapped(mapped, plan, n, z, z, a24) != 0);
    assert(ref_batch_begin_mapped_bytes(mapped, plan, record, 3) == 0);
    ref_batch_cancel(mapped);
    assert(ref_batch_step(mapped, 1, 5, &b) == REF_ECM_CANCELLED);
    assert(b.completed == 0 && b.actions == 0);
    assert(ref_batch_begin_mapped_bytes(mapped, plan, record, 3) == 0);
    assert(ref_batch_step(mapped, 1, 5, &b) == REF_ECM_FACTOR);
    assert(b.completed == 1 && b.actions == 1 && b.factor_stage == 0);
    assert(ref_batch_factor(mapped, factor_b) == 0 && mpz_cmp_ui(factor_b, 137) == 0);
    mpz_clears(n, x, z, a24, scratch, factor_a, factor_b, NULL);
    ref_batch_destroy(ordinary);
    ref_batch_destroy(mapped);
    ref_plan_destroy(plan);
}

typedef struct {
    size_t calls;
    unsigned supplied_factor;
    unsigned long supplied_a24;
} source_fixture;

static ref_source_status source_curve(void *opaque, size_t index,
    mpz_ptr x, mpz_ptr z, mpz_ptr a24, mpz_ptr factor)
{
    source_fixture *fixture = opaque;
    ++fixture->calls;
    if (fixture->supplied_factor) {
        mpz_set_ui(factor, fixture->supplied_factor);
        return REF_SOURCE_FACTOR;
    }
    if (fixture->supplied_a24) {
        assert(index == fixture->calls - 1);
        mpz_set_ui(x, 44 * 44 * 44);
        mpz_set_ui(z, 28 * 28 * 28);
        mpz_set_ui(a24, fixture->supplied_a24);
        return REF_SOURCE_CURVE;
    }
    if (index == 0) {
        return fixture->calls == 1 ? REF_SOURCE_PENDING : REF_SOURCE_SKIP;
    }
    if (index == 1) {
        return REF_SOURCE_SATURATED;
    }
    if (index == 2) {
        mpz_set_ui(x, 1);
        mpz_set_ui(z, 0);
        mpz_set_ui(a24, 138);
        return REF_SOURCE_CURVE;
    }
    return REF_SOURCE_ERROR;
}

static void test_curve_source(void)
{
    const unsigned char n_bytes[] = {2, 27, 249};
    const uint64_t sigma = 7;
    mpz_t n, factor;
    mpz_init_set_ui(n, 137 * 1009);
    mpz_init(factor);
    ref_plan *plan = ref_plan_create_prac(11, 47, 210, 0, 0, 0);
    ref_batch *batch = ref_batch_create();
    assert(plan && batch);
    source_fixture fixture = {0};
    ref_progress progress;

    assert(ref_batch_begin_source(batch, plan, n, source_curve, &fixture, 0) != 0);
    assert(ref_batch_begin_source_bytes(batch, plan, n_bytes, sizeof(n_bytes),
                                        source_curve, &fixture, 4) == 0);
    assert(ref_batch_step(batch, 1, 5, &progress) == REF_ECM_MORE);
    assert(progress.completed == 0 && progress.actions == 1 && fixture.calls == 1);
    assert(ref_batch_begin(batch, plan, n, &sigma, 1) != 0);
    assert(ref_batch_step(batch, 3, 5, &progress) == REF_ECM_FACTOR);
    assert(progress.completed == 3 && progress.outcome_curve == 2);
    assert(progress.saturated == 1 && progress.actions == 4 && fixture.calls == 4);
    assert(progress.factor_stage == 0 && ref_batch_factor(batch, factor) == 0);
    assert(mpz_cmp_ui(factor, 137) == 0);

    /* Rebinding a stopped owner to sigmas clears the borrowed C source. */
    fixture.calls = 0;
    assert(ref_batch_begin_source(batch, plan, n, source_curve, &fixture, 3) == 0);
    assert(ref_batch_step(batch, 1, 5, &progress) == REF_ECM_MORE);
    ref_batch_cancel(batch);
    assert(ref_batch_step(batch, 1, 5, &progress) == REF_ECM_CANCELLED);
    assert(progress.completed == 0 && progress.actions == 1 && fixture.calls == 1);
    assert(ref_batch_begin(batch, plan, n, &sigma, 1) == 0);
    ref_status status;
    do { status = ref_batch_step(batch, 32, 5, &progress); } while (status == REF_ECM_MORE);
    assert(status == REF_ECM_FACTOR && fixture.calls == 1);

    fixture.supplied_factor = 42;
    assert(ref_batch_begin_source(batch, plan, n, source_curve, &fixture, 1) == 0);
    assert(ref_batch_step(batch, 1, 5, &progress) == REF_ECM_ERROR);
    assert(progress.actions == 1 && progress.completed == 0);
    assert(ref_batch_factor(batch, factor) != 0);

    fixture.supplied_factor = 1009;
    fixture.calls = 0;
    assert(ref_batch_begin_source(batch, plan, n, source_curve, &fixture, 2) == 0);
    assert(ref_batch_step(batch, 2, 5, &progress) == REF_ECM_FACTOR);
    assert(progress.actions == 1 && progress.completed == 1 && fixture.calls == 1);
    assert(progress.factor_stage == 0 && ref_batch_factor(batch, factor) == 0);
    assert(mpz_cmp_ui(factor, 1009) == 0);

    ref_batch_destroy(batch);
    ref_plan_destroy(plan);
    mpz_clears(n, factor, NULL);
}

static void test_team(void)
{
    ref_plan *plan = ref_plan_create(11, 47);
    ref_team *team = ref_team_create(4);
    assert(plan && team);
    assert(!ref_team_create(1));

    unsigned char n[] = {0x01, 0x8E, 0x15}; /* 101 * 1009 */
    const uint64_t sigmas[] = {808, 8072};
    ref_progress progress;
    assert(ref_team_begin_bytes(team, plan, n, sizeof(n), sigmas, 2) == 0);
    assert(ref_team_step(team, 4, 4, &progress) == REF_ECM_FACTOR);
    assert(progress.completed == 1 && progress.outcome_curve == 0);
    assert(progress.actions == 2 && ref_team_discarded_actions(team) == 1);
    assert(ref_team_peak_workers(team) == 2);
    unsigned char factor[REF_INTEGER_BYTES];
    assert(ref_team_factor_bytes(team, factor) == 1 && factor[0] == 101);

    assert(ref_team_begin_bytes(team, plan, n, sizeof(n), sigmas, 2) == 0);
    ref_team_cancel(team);
    assert(ref_team_step(team, 4, 4, &progress) == REF_ECM_CANCELLED);
    assert(progress.actions == 0 && progress.completed == 0);
    ref_team_abandon(team);
    ref_team_destroy(team);
    ref_plan_destroy(plan);
}

static void test_team_curve_source(void)
{
    const unsigned char n_bytes[] = {2, 27, 249};
    const uint64_t sigma = 7;
    ref_plan *plan = ref_plan_create(11, 47);
    ref_team *team = ref_team_create(2);
    assert(plan && team);
    source_fixture fixture = {0};
    ref_progress progress;
    unsigned char factor[REF_INTEGER_BYTES];

    assert(ref_team_begin_source_bytes(team, plan, n_bytes, sizeof(n_bytes),
                                       source_curve, &fixture, 4) == 0);
    assert(ref_team_step(team, 1, 5, &progress) == REF_ECM_MORE);
    assert(progress.completed == 0 && progress.actions == 1 && fixture.calls == 1);
    assert(ref_team_step(team, 2, 5, &progress) == REF_ECM_MORE);
    assert(progress.completed == 2 && progress.actions == 3 && fixture.calls == 3);
    assert(ref_team_step(team, 10, 5, &progress) == REF_ECM_FACTOR);
    assert(progress.outcome_curve == 2 && progress.completed == 3);
    assert(progress.saturated == 1 && progress.actions == 4 && fixture.calls == 4);
    assert(ref_team_peak_workers(team) == 0);
    assert(ref_team_factor_bytes(team, factor) == 1 && factor[0] == 137);

    fixture.calls = 0;
    assert(ref_team_begin_source_bytes(team, plan, n_bytes, sizeof(n_bytes),
                                       source_curve, &fixture, 4) == 0);
    assert(ref_team_step(team, 1, 5, &progress) == REF_ECM_MORE);
    ref_team_cancel(team);
    assert(ref_team_step(team, 8, 5, &progress) == REF_ECM_CANCELLED);
    assert(progress.actions == 1 && progress.completed == 0 && fixture.calls == 1);
    assert(ref_team_begin_bytes(team, plan, n_bytes, sizeof(n_bytes), &sigma, 1) == 0);
    ref_status status;
    do { status = ref_team_step(team, 64, 5, &progress); } while (status == REF_ECM_MORE);
    assert(status == REF_ECM_FACTOR && fixture.calls == 1);

    /* Two live lanes start from the known mapped stage-two curve. Their
     * factors tie, so the earlier one wins and the second stays charged. */
    mpz_t n, inverse, denominator;
    mpz_init_set_ui(n, 137 * 1009);
    mpz_init(inverse);
    mpz_init_set_ui(denominator, 16 * 44 * 44 * 44 * 28);
    assert(mpz_invert(inverse, denominator, n));
    mpz_mul_ui(inverse, inverse, 16 * 16 * 16 * (28 + 3 * 44));
    mpz_neg(inverse, inverse);
    mpz_mod(inverse, inverse, n);
    fixture = (source_fixture){.supplied_a24 = mpz_get_ui(inverse)};
    mpz_clears(n, inverse, denominator, NULL);

    assert(ref_team_begin_source_bytes(team, plan, n_bytes, sizeof(n_bytes),
                                       source_curve, &fixture, 3) == 0);
    do { status = ref_team_step(team, 512, 5, &progress); } while (status == REF_ECM_MORE);
    assert(status == REF_ECM_FACTOR && progress.factor_stage == 2);
    assert(progress.completed == 1 && progress.outcome_curve == 0 && fixture.calls == 2);
    assert(ref_team_peak_workers(team) == 2 && ref_team_discarded_actions(team) > 1);
    assert(ref_team_factor_bytes(team, factor) == 1 && factor[0] == 137);

    ref_team_destroy(team);
    ref_plan_destroy(plan);
}

#ifdef REF_WITH_POLYNOMIAL
#include "../../ecm/polynomial_native/internal.h"
#include <string.h>

static void test_direct_polynomial_inverse(void)
{
    if (!(polynomial_simd_capabilities() & 4)) {
        return;
    }
    enum { COEFFICIENTS = 37, PRECISION = 65, WIDTH = 64 };
    const size_t widths[] = {1, 25, 32, 33, 40, WIDTH};
    const size_t precisions[] = {1, 9, 16, 17, 32, 33, 64, PRECISION};
    unsigned char modulus[WIDTH], input[COEFFICIENTS * WIDTH];
    unsigned char output[PRECISION * WIDTH];
    mpz_t n, coefficient, sum, inverse[PRECISION];
    mpz_inits(n, coefficient, sum, NULL);
    for (size_t i = 0; i < PRECISION; ++i) {
        mpz_init(inverse[i]);
    }

    /* The ring need not be a field. Only the constant coefficient of a
     * must be a unit. Check a*g = 1 independently of either POLYNOMIAL algorithm. */
    for (size_t w = 0; w < sizeof(widths) / sizeof(widths[0]); ++w) {
        size_t width = widths[w];
        for (size_t j = 0; j < width; ++j) {
            modulus[j] = 255;
            input[j] = 0;
        }
        input[width - 1] = 1;
        for (size_t i = 1; i < COEFFICIENTS; ++i) {
            for (size_t j = 0; j < width; ++j) {
                input[i * width + j] = (37 * i + 19 * j) % 255;
            }
        }
        mpz_import(n, width, 1, 1, 0, 0, modulus);
        const polynomial_options options = {.decode_window = 1, .middle_cutoff = 32};
        polynomial_context *context = polynomial_create(modulus, width, &options, NULL, NULL);
        assert(context && polynomial_execution(context, 6) == POLYNOMIAL_OK);

        for (size_t i = 0; i < sizeof(precisions) / sizeof(precisions[0]); ++i) {
            size_t limit = precisions[i];
            assert(polynomial_execute(context, POLYNOMIAL_INVERSE, input, COEFFICIENTS,
                                 NULL, 0, 0, limit) == POLYNOMIAL_OK);
            assert(polynomial_output_count(context) == limit);
            assert(polynomial_output(context, output, limit * width) == POLYNOMIAL_OK);
            for (size_t k = 0; k < limit; ++k) {
                mpz_import(inverse[k], width, 1, 1, 0, 0, output + k * width);
                assert(mpz_cmp(inverse[k], n) < 0);
                mpz_set_ui(sum, 0);
                for (size_t j = 0; j <= k && j < COEFFICIENTS; ++j) {
                    mpz_import(coefficient, width, 1, 1, 0, 0, input + j * width);
                    mpz_addmul(sum, coefficient, inverse[k - j]);
                }
                mpz_mod(sum, sum, n);
                assert(mpz_cmp_ui(sum, k == 0) == 0);
            }
        }
#if GMP_NUMB_BITS == 64
        size_t limbs = mpz_size(n);
        assert(context->packed_reciprocal_limbs ==
               ((limbs == 4 || limbs == 5) ? limbs : 0));
#endif
        polynomial_destroy(context);
    }
    for (size_t i = 0; i < PRECISION; ++i) {
        mpz_clear(inverse[i]);
    }
    mpz_clears(n, coefficient, sum, NULL);
}

static void test_direct_polynomial_evaluation(void)
{
    if (!(polynomial_simd_capabilities() & 4)) {
        return;
    }
    enum { COEFFICIENTS = 73, ROOTS = 35, MODULUS = 255 };
    unsigned char n = MODULUS, input[COEFFICIENTS], roots[ROOTS], values[ROOTS];
    for (size_t i = 0; i < COEFFICIENTS; ++i) {
        input[i] = (9 + 19 * i) % MODULUS;
    }
    /* Repeated roots and zero divisors exercise evaluation over a ring.
     * Odd tree sizes force unequal sibling degrees in the transpose. */
    for (size_t i = 0; i < ROOTS; ++i) {
        roots[i] = 3 * (i % 17);
    }
    const polynomial_options options = {
        .evaluation = 1, .decode_window = 1, .middle_cutoff = 32
    };
    polynomial_context *context = polynomial_create(&n, 1, &options, NULL, NULL);
    assert(context && polynomial_execution(context, 6) == POLYNOMIAL_OK);
    assert(polynomial_execute(context, POLYNOMIAL_EVALUATE, input, COEFFICIENTS,
                         roots, ROOTS, 0, 0) == POLYNOMIAL_OK);
    assert(polynomial_output_count(context) == ROOTS);
    assert(polynomial_output(context, values, ROOTS) == POLYNOMIAL_OK);
    for (size_t i = 0; i < ROOTS; ++i) {
        unsigned expected = 0;
        for (size_t j = COEFFICIENTS; j > 0; --j) {
            expected = (expected * roots[i] + input[j - 1]) % MODULUS;
        }
        assert(values[i] == expected);
    }
    polynomial_destroy(context);
}

static void test_compact_polynomial_tree(void)
{
    enum { COEFFICIENTS = 55, ROOTS = 93, MODULUS = 35 };
    unsigned char n = MODULUS, input[COEFFICIENTS], roots[ROOTS];
    unsigned char expected[ROOTS], actual[ROOTS];
    const size_t sizes[] = {31, 93, 1, 93};
    polynomial_options options = {.evaluation = 1, .middle_cutoff = 32};
    polynomial_context *nested = polynomial_create(&n, 1, &options, NULL, NULL);
    options.tree_layout = POLYNOMIAL_TREE_COMPACT;
    polynomial_context *compact = polynomial_create(&n, 1, &options, NULL, NULL);
    assert(nested && compact);

    for (size_t i = 0; i < COEFFICIENTS; ++i) input[i] = (i * i + 9 * i) % MODULUS;
    for (size_t i = 0; i < ROOTS; ++i) roots[i] = (i * i + 6 * i) % MODULUS;

    assert(polynomial_fail_allocation(compact, 20) == POLYNOMIAL_OK);
    assert(polynomial_execute(compact, POLYNOMIAL_EVALUATE, input, COEFFICIENTS,
                         roots, ROOTS, 0, 0) == POLYNOMIAL_ALLOC);
    assert(polynomial_output_count(compact) == 0);
    assert(polynomial_fail_allocation(compact, 0) == POLYNOMIAL_OK);

    /* Rebind a partially allocated tree through uneven and singleton sizes. */
    for (size_t i = 0; i < sizeof(sizes) / sizeof(*sizes); ++i) {
        size_t count = sizes[i];
        uint64_t nested_start = polynomial_counter(nested, C_WORK);
        uint64_t compact_start = polynomial_counter(compact, C_WORK);
        assert(polynomial_execute(nested, POLYNOMIAL_EVALUATE, input, COEFFICIENTS,
                             roots, count, 0, 0) == POLYNOMIAL_OK);
        assert(polynomial_execute(compact, POLYNOMIAL_EVALUATE, input, COEFFICIENTS,
                             roots, count, 0, 0) == POLYNOMIAL_OK);
        assert(polynomial_counter(nested, C_WORK) - nested_start ==
               polynomial_counter(compact, C_WORK) - compact_start);
        assert(polynomial_output(nested, expected, count) == POLYNOMIAL_OK);
        assert(polynomial_output(compact, actual, count) == POLYNOMIAL_OK);
        assert(memcmp(expected, actual, count) == 0);
    }
    polynomial_destroy(compact);
    polynomial_destroy(nested);
}

typedef struct {
    polynomial_context *context;
    uint64_t after, tail_start;
    bool enabled, tail;
} rns_stop;

static int poll_rns(void *opaque)
{
    rns_stop *stop = opaque;
    if (stop->tail && polynomial_counter(stop->context, C_RNS_PRODUCTS) > stop->after) {
        uint64_t work = polynomial_counter(stop->context, C_WORK);
        if (!stop->tail_start) stop->tail_start = work;
        return work - stop->tail_start >= 128;
    }
    return stop->enabled &&
           polynomial_counter(stop->context, C_RNS_BUTTERFLIES) > stop->after;
}

static void test_late_short_rns_window(void)
{
    if (!(polynomial_simd_capabilities() & 4)) return;

    enum { LEFT = 480, RIGHT = 257, START = 256, MAX_WIDTH = 33 };
    unsigned char n[MAX_WIDTH], one[MAX_WIDTH];
    unsigned char left[LEFT * MAX_WIDTH], right[RIGHT * MAX_WIDTH];
    unsigned char expected[(LEFT - START) * MAX_WIDTH], actual[sizeof(expected)];
    memset(n, 255, sizeof(n));
    for (size_t i = 0; i < sizeof(left); ++i) left[i] = (19 * i + 3) % 255;
    for (size_t i = 0; i < sizeof(right); ++i) right[i] = (27 * i + 2) % 255;

    const struct {
        size_t width;
        uint32_t block;
        unsigned extension, mode;
        bool uses_rns;
    } cases[] = {
        {29, 480, 3, POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE, false},
        {30, 480, 3, POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE, true},
        {31, 240, 3, POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE, false},
        {31, 480, 1, POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE, false},
        {31, 480, 3, POLYNOMIAL_RNS_MONTGOMERY_CRT_MODE, false},
        {31, 480, 3, POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE, true},
        {32, 480, 3, POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE, true},
        {33, 480, 3, POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE, false},
    };
    const polynomial_options options = {.decode_window = 1, .middle_cutoff = 32};
    for (size_t i = 0; i < sizeof(cases) / sizeof(*cases); ++i) {
        size_t width = cases[i].width, bytes = (LEFT - START) * width;
        rns_stop stop = {0};
        polynomial_context *direct = polynomial_create(n, width, &options, NULL, NULL);
        polynomial_context *rns = polynomial_create(n, width, &options, poll_rns, &stop);
        assert(direct && rns);
        stop.context = rns;
        memset(one, 0, sizeof(one));
        one[width - 1] = 1;
        assert(polynomial_execution(direct, POLYNOMIAL_DIRECT_MODE) == POLYNOMIAL_OK);
        assert(polynomial_execution(rns, cases[i].mode) == POLYNOMIAL_OK);
        assert(polynomial_begin_extended(rns, one, one, one, 40000, 3000000,
                                 4620, cases[i].block, cases[i].extension) == POLYNOMIAL_OK);
        assert(polynomial_execute(direct, POLYNOMIAL_WINDOW, left, LEFT, right, RIGHT,
                             START, LEFT) == POLYNOMIAL_OK);
        assert(polynomial_output(direct, expected, bytes) == POLYNOMIAL_OK);

        /* Interrupt a selected short transform before it publishes output. */
        if (width == 31 && cases[i].uses_rns) {
            stop.enabled = true;
            assert(polynomial_execute(rns, POLYNOMIAL_WINDOW, left, LEFT, right, RIGHT,
                                 START, LEFT) == POLYNOMIAL_CANCELLED);
            assert(polynomial_output_count(rns) == 0 && polynomial_counter(rns, C_RNS_PRODUCTS) == 0);
            assert(polynomial_counter(rns, C_RNS_BUTTERFLIES) > 0);
            stop.enabled = false;
        }
        assert(polynomial_execute(rns, POLYNOMIAL_WINDOW, left, LEFT, right, RIGHT,
                             START, LEFT) == POLYNOMIAL_OK);
        assert(polynomial_output(rns, actual, bytes) == POLYNOMIAL_OK);
        assert(memcmp(actual, expected, bytes) == 0);
        assert(polynomial_counter(rns, C_RNS_PRODUCTS) == cases[i].uses_rns);
        polynomial_destroy(direct);
        polynomial_destroy(rns);
    }
}

#ifdef REF_SHORT_32K_PRODUCTS
static void test_short_32k_products(void)
{
    static const struct {
        size_t a, b, start, stop, period;
    } shapes[] = {
        {164, 480, 0, 643, 768},
        {163, 481, 0, 480, 768},
        {225, 225, 0, 225, 512},
        {65, 128, 64, 128, 128},
        {33, 64, 32, 64, 64},
    };
    const polynomial_options options = {.decode_window = 1, .middle_cutoff = 32};
    for (size_t width = 30; width <= 32; ++width) {
        unsigned char n[32], one[32] = {0};
        memset(n, 255, width);
        if (width == 32) n[0] = 15;
        one[width - 1] = 1;
        polynomial_context *context = polynomial_create(n, width, &options, NULL, NULL);
        assert(context);
        assert(polynomial_execution(context, POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE) == POLYNOMIAL_OK);
        assert(polynomial_begin_extended(context, one, one, one, 32000, 3000000,
                                 4620, 480, 3) == POLYNOMIAL_OK);

        polynomial_poly a = {0}, b = {0}, output = {0};
        mpz_t expected;
        mpz_init(expected);

        for (size_t i = 0; i < sizeof(shapes) / sizeof(*shapes); ++i) {
            size_t a_length = shapes[i].a, b_length = shapes[i].b;
            size_t start = shapes[i].start, stop = shapes[i].stop;
            size_t full = a_length + b_length - 1;
            assert(polynomial_resize(context, &a, a_length) == POLYNOMIAL_OK);
            assert(polynomial_resize(context, &b, b_length) == POLYNOMIAL_OK);
            for (size_t j = 0; j < a_length; ++j) {
                mpz_sub_ui(a.v[j], context->n, 1 + 17 * j);
            }
            for (size_t j = 0; j < b_length; ++j) {
                mpz_sub_ui(b.v[j], context->n, 3 + 97 * j);
            }

            assert(polynomial_rns_period(context, &b, &a, start, stop, full) == shapes[i].period);
            assert(polynomial_rns_period(context, &a, &b, start, stop - 1, full) == 0);
            uint64_t products = polynomial_counter(context, C_RNS_PRODUCTS);
            assert(polynomial_packed(context, &output, &a, &b, start, stop) == POLYNOMIAL_OK);
            assert(polynomial_counter(context, C_RNS_PRODUCTS) == products + 1);
            assert(output.length == stop - start);

            /* Compare each coefficient with its full integer dot product. */
            for (size_t k = start; k < stop; ++k) {
                size_t first = k < b_length ? 0 : k - b_length + 1;
                size_t last = k < a_length ? k + 1 : a_length;
                mpz_set_ui(expected, 0);
                for (size_t j = first; j < last; ++j) {
                    mpz_addmul(expected, a.v[j], b.v[k - j]);
                }
                mpz_mod(expected, expected, context->n);
                assert(mpz_cmp(output.v[k - start], expected) == 0);
            }
        }

        assert(polynomial_begin_extended(context, one, one, one, 32000, 3000000,
                                 4620, 480, 1) == POLYNOMIAL_OK);
        assert(polynomial_rns_period(context, &a, &b, 32, 64, 96) == 0);
        mpz_clear(expected);
        polynomial_clear(&a);
        polynomial_clear(&b);
        polynomial_clear(&output);
        polynomial_destroy(context);
    }
}
#endif

#ifdef REF_CUBIC_CURSOR_32K
typedef struct {
    polynomial_context *context;
    uint64_t points;
} cursor_cancellation;

static int cancel_first_cubic_block(void *argument)
{
    polynomial_context *context = argument;
    return context->giant_cursor.length == 1 && context->next == 7;
}

static int cancel_second_cubic_block(void *argument)
{
    cursor_cancellation *state = argument;
    return state->context->next == 487 &&
        state->context->counts[C_POINT] > state->points;
}

static polynomial_context *create_cursor_context(const unsigned char *n, size_t width)
{
    unsigned char x[32] = {0}, z[32] = {0}, a24[32] = {0};
    x[width - 1] = 5;
    z[width - 1] = 1;
    a24[width - 1] = 9;
    const polynomial_options options = {
        .tree_layout = POLYNOMIAL_TREE_COMPACT, .middle_cutoff = 32, .decode_window = 1,
        .small_kernels = 1, .target_inverse = 1, .tight_inverse = 1,
    };
    polynomial_context *c = polynomial_create(n, width, &options, NULL, NULL);
    assert(c);
    assert(polynomial_execution(c, POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE) == POLYNOMIAL_OK);
    assert(polynomial_begin_extended(c, x, z, a24, 32000, 3000000, 4620, 480, 3) == POLYNOMIAL_OK);
    return c;
}

static void same_cubic_polynomial(const polynomial_poly *left, const polynomial_poly *right)
{
    assert(left->length == right->length);
    for (size_t i = 0; i < left->length; ++i) {
        assert(mpz_cmp(left->v[i], right->v[i]) == 0);
    }
}

static void test_cubic_cursor(size_t width)
{
    mpz_t n;
    mpz_init_set_ui(n, 1);
    mpz_mul_2exp(n, n, 8 * width - 5);
    mpz_add_ui(n, n, 19139);
    mpz_nextprime(n, n);
    unsigned char bytes[32] = {0};
    size_t written;
    mpz_export(bytes, &written, 1, 1, 0, 0, n);
    assert(written == width);

    polynomial_context *c = create_cursor_context(bytes, width);
    polynomial_context *reference = create_cursor_context(bytes, width);
    c->poll = cancel_first_cubic_block;
    c->opaque = c;
    assert(polynomial_advance(c, 1, 0) == POLYNOMIAL_CANCELLED);
    assert(c->next == 7 && c->giant_cursor.length == 1 && c->counts[C_BLOCKS] == 0);
    c->poll = NULL;
    assert(polynomial_advance(c, 1, 0) == POLYNOMIAL_OK);
    assert(polynomial_advance(reference, 1, 0) == POLYNOMIAL_OK);
    assert(c->next == 487 && c->giant_cursor.length == 1);
    assert(mpz_size(c->giant_cursor.v[0]) * sizeof(mp_limb_t) == 10448);
    same_cubic_polynomial(&c->h, &reference->h);

    cursor_cancellation state = {c, c->counts[C_POINT]};
    c->poll = cancel_second_cubic_block;
    c->opaque = &state;
    assert(polynomial_advance(c, 1, 1) == POLYNOMIAL_CANCELLED);
    assert(c->next == 487 && c->giant_cursor.length == 1 && c->counts[C_BLOCKS] == 1);
    same_cubic_polynomial(&c->h, &reference->h);
    c->poll = NULL;

    reference->giant_cursor.length = 0;
    unsigned baseline = polynomial_advance(reference, 1, 1);
    assert(baseline == POLYNOMIAL_COMPLETE);
    assert(polynomial_advance(c, 1, 1) == (int)baseline);
    assert(c->next == 650 && c->counts[C_BLOCKS] == 2);
    same_cubic_polynomial(&c->h, &reference->h);

    unsigned char x[32] = {0}, z[32] = {0}, a24[32] = {0};
    x[width - 1] = 13;
    z[width - 1] = 1;
    a24[width - 1] = 11;
    assert(polynomial_begin_extended(c, x, z, a24, 32000, 3000000, 4620, 480, 3) == POLYNOMIAL_OK);
    assert(c->giant_cursor.length == 0 && c->next == 7);
    polynomial_destroy(reference);
    polynomial_destroy(c);
    mpz_clear(n);
}
#endif

static void test_shared_rns_tables(void)
{
    if (!(polynomial_simd_capabilities() & 4)) return;

    enum { WIDTH = 33, START = 256, STOP = 512 };
    unsigned char n[WIDTH];
    memset(n, 255, sizeof(n));
    const polynomial_options options = {.decode_window = 1, .middle_cutoff = 32};
    polynomial_context *direct = polynomial_create(n, WIDTH, &options, NULL, NULL);
    polynomial_context *first = polynomial_create(n, WIDTH, &options, NULL, NULL);
    n[WIDTH - 1] -= 2;
    polynomial_context *second = polynomial_create(n, WIDTH, &options, NULL, NULL);
    polynomial_rns_tables *tables = polynomial_rns_tables_create();
    assert(direct && first && second && tables);
    assert(polynomial_bind_rns_tables(first, tables) == POLYNOMIAL_OK);
    assert(polynomial_bind_rns_tables(second, tables) == POLYNOMIAL_OK);

    polynomial_poly a = {0}, b = {0}, expected = {0}, actual = {0};
    assert(polynomial_resize(direct, &a, 257) == POLYNOMIAL_OK);
    assert(polynomial_resize(direct, &b, 512) == POLYNOMIAL_OK);
    for (size_t i = 0; i < a.length; ++i) mpz_sub_ui(a.v[i], second->n, 17 * i + 1);
    for (size_t i = 0; i < b.length; ++i) mpz_sub_ui(b.v[i], second->n, 29 * i + 1);
    assert(polynomial_window(direct, &expected, &a, &b, START, STOP) == POLYNOMIAL_OK);

    /* Four allocations reserve the private RNS owner and its arrays.
     * A failed first twiddle must leave the common slot unpublished. */
    assert(polynomial_resize(first, &actual, STOP - START) == POLYNOMIAL_OK);
    uint64_t empty = polynomial_rns_tables_bytes(tables);
    assert(polynomial_fail_allocation(first, 5) == POLYNOMIAL_OK);
    assert(polynomial_rns_window(first, &actual, &a, &b, START, STOP, 512) == POLYNOMIAL_ALLOC);
    assert(polynomial_rns_tables_bytes(tables) == empty);
    first->error = POLYNOMIAL_OK;
    assert(polynomial_rns_window(first, &actual, &a, &b, START, STOP, 512) == POLYNOMIAL_OK);
    for (size_t i = 0; i < actual.length; ++i) assert(mpz_cmp(actual.v[i], expected.v[i]) == 0);
    uint64_t filled = polynomial_rns_tables_bytes(tables);
    assert(filled > empty);
    assert(polynomial_bind_rns_tables(first, NULL) == POLYNOMIAL_INVALID);
    polynomial_destroy(first);

    /* The new modulus rebuilds private CRT coefficients while the prime
     * transforms retain exactly the same storage. */
    polynomial_destroy(direct);
    direct = polynomial_create(n, WIDTH, &options, NULL, NULL);
    assert(direct);
    assert(polynomial_window(direct, &expected, &a, &b, START, STOP) == POLYNOMIAL_OK);
    assert(polynomial_rns_window(second, &actual, &a, &b, START, STOP, 512) == POLYNOMIAL_OK);
    for (size_t i = 0; i < actual.length; ++i) assert(mpz_cmp(actual.v[i], expected.v[i]) == 0);
    assert(polynomial_rns_tables_bytes(tables) == filled);
    polynomial_clear(&a); polynomial_clear(&b); polynomial_clear(&expected); polynomial_clear(&actual);
    polynomial_destroy(direct);
    polynomial_destroy(second);
    polynomial_rns_tables_destroy(tables);
}

static void test_rns_polynomial_window(unsigned mode)
{
    if (!(polynomial_simd_capabilities() & 4)) {
        return;
    }
    enum { LEFT = 1024, RIGHT = 513, START = 512, WIDTH = 33 };
    unsigned char n[WIDTH], x[WIDTH] = {0}, z[WIDTH] = {0}, a24[WIDTH] = {0};
    unsigned char left[LEFT * WIDTH], right[RIGHT * WIDTH];
    unsigned char expected[(LEFT - START) * WIDTH], actual[sizeof(expected)];
    memset(n, 255, sizeof(n));
    x[WIDTH - 1] = 3;
    z[WIDTH - 1] = 1;
    a24[WIDTH - 1] = 42;
    for (size_t i = 0; i < sizeof(left); ++i) left[i] = (19 * i + 3) % 255;
    for (size_t i = 0; i < sizeof(right); ++i) right[i] = (27 * i + 2) % 255;

    const polynomial_options options = {.decode_window = 1, .middle_cutoff = 32};
    rns_stop stop = {0};
    polynomial_context *direct = polynomial_create(n, WIDTH, &options, NULL, NULL);
    polynomial_context *rns = polynomial_create(n, WIDTH, &options, poll_rns, &stop);
    assert(direct && rns);
    stop.context = rns;
    assert(polynomial_execution(direct, POLYNOMIAL_DIRECT_MODE) == POLYNOMIAL_OK);
    assert(polynomial_execution(rns, mode) == POLYNOMIAL_OK);
    assert(polynomial_begin(rns, x, z, a24, 250000, 130000000, 30030, 2160) == POLYNOMIAL_OK);
    assert(polynomial_execute(direct, POLYNOMIAL_WINDOW, left, LEFT, right, RIGHT,
                         START, LEFT) == POLYNOMIAL_OK);
    assert(polynomial_output(direct, expected, sizeof(expected)) == POLYNOMIAL_OK);
    assert(polynomial_execute(rns, POLYNOMIAL_WINDOW, left, LEFT, right, RIGHT,
                         START, LEFT) == POLYNOMIAL_OK);
    assert(polynomial_output(rns, actual, sizeof(actual)) == POLYNOMIAL_OK);
    assert(memcmp(actual, expected, sizeof(actual)) == 0);
    assert(polynomial_counter(rns, C_RNS_PRODUCTS) == 1);
    assert(polynomial_rns_bytes(rns) > 0);

    stop.after = polynomial_counter(rns, C_RNS_BUTTERFLIES);
    stop.enabled = true;
    assert(polynomial_execute(rns, POLYNOMIAL_WINDOW, left, LEFT, right, RIGHT,
                         START, LEFT) == POLYNOMIAL_CANCELLED);
    assert(polynomial_output_count(rns) == 0 && polynomial_counter(rns, C_RNS_PRODUCTS) == 1);
    assert(polynomial_counter(rns, C_RNS_BUTTERFLIES) > stop.after);

    stop.enabled = false;
    assert(polynomial_execute(rns, POLYNOMIAL_WINDOW, left, LEFT, right, RIGHT,
                         START, LEFT) == POLYNOMIAL_OK);
    assert(polynomial_output(rns, actual, sizeof(actual)) == POLYNOMIAL_OK);
    assert(memcmp(actual, expected, sizeof(actual)) == 0);
    assert(polynomial_counter(rns, C_RNS_PRODUCTS) == 2);

    unsigned char full_expected[(2 * RIGHT - 1) * WIDTH];
    unsigned char full_actual[sizeof(full_expected)];
    memset(left + (RIGHT - 1) * WIDTH, 0, WIDTH);
    memset(right + (RIGHT - 1) * WIDTH, 0, WIDTH);
    left[RIGHT * WIDTH - 1] = right[RIGHT * WIDTH - 1] = 1;
    assert(polynomial_execute(direct, POLYNOMIAL_MUL, left, RIGHT, right, RIGHT, 0, 0) == POLYNOMIAL_OK);
    assert(polynomial_output(direct, full_expected, sizeof(full_expected)) == POLYNOMIAL_OK);
    assert(polynomial_execute(rns, POLYNOMIAL_MUL, left, RIGHT, right, RIGHT, 0, 0) == POLYNOMIAL_OK);
    assert(polynomial_output(rns, full_actual, sizeof(full_actual)) == POLYNOMIAL_OK);
    assert(memcmp(full_actual, full_expected, sizeof(full_actual)) == 0);
    assert(polynomial_counter(rns, C_RNS_PRODUCTS) == 3);
    stop.after = polynomial_counter(rns, C_RNS_BUTTERFLIES);
    stop.enabled = true;
    assert(polynomial_execute(rns, POLYNOMIAL_MUL, left, RIGHT, right, RIGHT, 0, 0) == POLYNOMIAL_CANCELLED);
    assert(polynomial_output_count(rns) == 0 && polynomial_counter(rns, C_RNS_PRODUCTS) == 3);
    stop.enabled = false;
    stop.tail = true;
    stop.after = 3;
    assert(polynomial_execute(rns, POLYNOMIAL_MUL, left, RIGHT, right, RIGHT, 0, 0) == POLYNOMIAL_CANCELLED);
    assert(polynomial_output_count(rns) == 0 && polynomial_counter(rns, C_RNS_PRODUCTS) == 4);
    assert(stop.tail_start && polynomial_counter(rns, C_WORK) - stop.tail_start == 128);
    stop.tail = false;
    assert(polynomial_execute(rns, POLYNOMIAL_MUL, left, RIGHT, right, RIGHT, 0, 0) == POLYNOMIAL_OK);
    assert(polynomial_output(rns, full_actual, sizeof(full_actual)) == POLYNOMIAL_OK);
    assert(memcmp(full_actual, full_expected, sizeof(full_actual)) == 0);

    /* Nonmonic lengths 513 by 513 need the 1536-term mixed transform. */
    uint64_t transforms = polynomial_counter(rns, C_RNS_PRODUCTS);
    left[RIGHT * WIDTH - 1] = right[RIGHT * WIDTH - 1] = 2;
    assert(polynomial_execute(direct, POLYNOMIAL_MUL, left, RIGHT, right, RIGHT, 0, 0) == POLYNOMIAL_OK);
    assert(polynomial_output(direct, full_expected, sizeof(full_expected)) == POLYNOMIAL_OK);

    stop.after = polynomial_counter(rns, C_RNS_BUTTERFLIES);
    stop.enabled = true;
    assert(polynomial_execute(rns, POLYNOMIAL_MUL, left, RIGHT, right, RIGHT, 0, 0) == POLYNOMIAL_CANCELLED);
    assert(polynomial_output_count(rns) == 0 && polynomial_counter(rns, C_RNS_PRODUCTS) == transforms);
    assert(polynomial_counter(rns, C_RNS_BUTTERFLIES) > stop.after);

    stop.enabled = false;
    assert(polynomial_execute(rns, POLYNOMIAL_MUL, left, RIGHT, right, RIGHT, 0, 0) == POLYNOMIAL_OK);
    assert(polynomial_output(rns, full_actual, sizeof(full_actual)) == POLYNOMIAL_OK);
    assert(memcmp(full_actual, full_expected, sizeof(full_actual)) == 0);
    assert(polynomial_counter(rns, C_RNS_PRODUCTS) == transforms + 1);

    /* Cover the mixed full product and binary middle product that motivated
     * asymmetric admission. Either minimum length can keep GMP packing. */
    const struct {
        size_t left, right, start, stop;
        bool uses_rns;
    } shapes[] = {
        {513, 209, 0, 721, true},
        /* 820 coefficients fit the padding allowance for period 1024. */
        {513, 307, 0, 819, false},
        {513, 308, 0, 820, true},
        {513, 308, 171, 820, true},
        {257, 512, 256, 512, true},
        {512, 191, 0, 702, false},
        {511, 209, 0, 719, false},
        {256, 129, 128, 256, true},
        {129, 256, 128, 256, true},
        {256, 129, 127, 255, false},
        {256, 129, 129, 257, false},
        {129, 129, 0, 257, false},
        {257, 257, 0, 513, false},
    };
    for (size_t i = 0; i < sizeof(shapes) / sizeof(*shapes); ++i) {
        size_t size = (shapes[i].stop - shapes[i].start) * WIDTH;
        transforms = polynomial_counter(rns, C_RNS_PRODUCTS);
        assert(polynomial_execute(direct, POLYNOMIAL_WINDOW, left, shapes[i].left,
                             right, shapes[i].right, shapes[i].start,
                             shapes[i].stop) == POLYNOMIAL_OK);
        assert(polynomial_execute(rns, POLYNOMIAL_WINDOW, left, shapes[i].left,
                             right, shapes[i].right, shapes[i].start,
                             shapes[i].stop) == POLYNOMIAL_OK);
        assert(polynomial_output(direct, full_expected, size) == POLYNOMIAL_OK);
        assert(polynomial_output(rns, full_actual, size) == POLYNOMIAL_OK);
        assert(memcmp(full_actual, full_expected, size) == 0);
        assert(polynomial_counter(rns, C_RNS_PRODUCTS) == transforms + shapes[i].uses_rns);
    }

    /* Removing the two leading ones permits a binary transform for each
     * short full product. Retain exact coefficients including the top one. */
    const size_t monic_lengths[] = {129, 257};
    for (size_t i = 0; i < sizeof(monic_lengths) / sizeof(*monic_lengths); ++i) {
        size_t length = monic_lengths[i], bytes = (2 * length - 1) * WIDTH;
        memset(left + (length - 1) * WIDTH, 0, WIDTH);
        memset(right + (length - 1) * WIDTH, 0, WIDTH);
        left[length * WIDTH - 1] = right[length * WIDTH - 1] = 1;
        transforms = polynomial_counter(rns, C_RNS_PRODUCTS);
        assert(polynomial_execute(direct, POLYNOMIAL_MUL, left, length, right, length, 0, 0) == POLYNOMIAL_OK);
        assert(polynomial_execute(rns, POLYNOMIAL_MUL, left, length, right, length, 0, 0) == POLYNOMIAL_OK);
        assert(polynomial_output(direct, full_expected, bytes) == POLYNOMIAL_OK);
        assert(polynomial_output(rns, full_actual, bytes) == POLYNOMIAL_OK);
        assert(memcmp(full_expected, full_actual, bytes) == 0);
        assert(polynomial_counter(rns, C_RNS_PRODUCTS) == transforms + 1);
    }

    polynomial_context *narrow = polynomial_create(n + 1, WIDTH - 1, &options, NULL, NULL);
    assert(narrow && polynomial_execution(narrow, mode) == POLYNOMIAL_OK);
    assert(polynomial_begin(narrow, x + 1, z + 1, a24 + 1, 250000, 130000000, 30030, 2160) == POLYNOMIAL_OK);
    polynomial_poly short_a = {0}, short_b = {0};
    assert(polynomial_resize(narrow, &short_a, 256) == POLYNOMIAL_OK);
    assert(polynomial_resize(narrow, &short_b, 129) == POLYNOMIAL_OK);
    assert(polynomial_rns_period(narrow, &short_a, &short_b, 128, 256, 384) == 0);
    short_a.length = 129;
    mpz_set_ui(short_a.v[128], 1);
    mpz_set_ui(short_b.v[128], 1);
    assert(polynomial_rns_monic_period(narrow, &short_a, &short_b, 257) == 0);
    polynomial_clear(&short_a);
    polynomial_clear(&short_b);
    polynomial_destroy(narrow);
    polynomial_destroy(rns);
    polynomial_destroy(direct);
}

static int poll_cubic(void *opaque)
{
    return polynomial_counter(opaque, C_POINT) >= 12;
}

static void test_rebound_wheel_geometry(void)
{
    const unsigned char n = 35, x = 5, z = 1, a24 = 2, invalid_x = 36;
    const unsigned thirty[] = {1, 7, 11, 13};
    const unsigned forty_two[] = {1, 5, 11, 13, 17, 19};
    const polynomial_options options = {.middle_cutoff = 32};
    polynomial_context *context = polynomial_create(&n, 1, &options, NULL, NULL);
    assert(context);

    assert(polynomial_begin(context, &x, &z, &a24, 100, 500, 30, 4) == POLYNOMIAL_OK);
    assert(context->degree == 4);
    assert(memcmp(context->babies, thirty, sizeof(thirty)) == 0);

    /* A failed import after a wheel switch must not leave stale offsets
     * under either wheel's identity. */
    assert(polynomial_begin(context, &invalid_x, &z, &a24, 100, 500, 42, 6) == POLYNOMIAL_INVALID);
    assert(polynomial_begin(context, &x, &z, &a24, 120, 550, 42, 5) == POLYNOMIAL_OK);
    assert(context->degree == 6);
    assert(memcmp(context->babies, forty_two, sizeof(forty_two)) == 0);
    assert(polynomial_begin(context, &x, &z, &a24, 100, 500, 30, 5) == POLYNOMIAL_INVALID);
    assert(polynomial_begin(context, &x, &z, &a24, 100, 500, 30, 4) == POLYNOMIAL_OK);
    assert(context->degree == 4);
    assert(memcmp(context->babies, thirty, sizeof(thirty)) == 0);
    polynomial_destroy(context);
}

static void test_dickson_continuation(void)
{
    /* On p=2111, D3(101) and D3(210) agree up to sign on the
     * chosen point. No linear baby/giant pair collides modulo p. */
    const unsigned char n[] = {0x01, 0x07, 0xdf, 0xff, 0xff, 0xff, 0xff, 0xff, 0xf7, 0xc1};
    unsigned char x[sizeof(n)] = {0}, z[sizeof(n)] = {0}, a24[sizeof(n)] = {0};
    x[sizeof(n) - 1] = 3;
    z[sizeof(n) - 1] = 1;
    a24[sizeof(n) - 1] = 42;
    const polynomial_options options = {.middle_cutoff = 32};
    polynomial_context *context = polynomial_create(n, sizeof(n), &options, NULL, NULL);
    assert(context);
    assert(polynomial_begin(context, x, z, a24, 210, 500, 210, 24) == POLYNOMIAL_OK);
    assert(polynomial_advance(context, 1, 1) == POLYNOMIAL_COMPLETE);
    assert(polynomial_begin_extended(context, x, z, a24, 210, 500, 30, 4, 3) == POLYNOMIAL_INVALID);
    assert(polynomial_begin_extended(context, x, z, a24, 210, 500, 210, 24, 2) == POLYNOMIAL_INVALID);

    assert(polynomial_begin_extended(context, x, z, a24, 210, 500, 210, 24, 3) == POLYNOMIAL_OK);
    context->poll = poll_cubic;
    context->opaque = context;
    assert(polynomial_advance(context, 1, 1) == POLYNOMIAL_CANCELLED);
    assert(context->next == context->first && !context->ready);
    assert(mpz_cmp_ui(context->factor, 0) == 0);
    context->poll = NULL;
    assert(polynomial_advance(context, 1, 1) == POLYNOMIAL_FACTOR);
    assert(context->event == 20 && mpz_cmp_ui(context->factor, 2111) == 0);

    /* The coordinate scale x' = 3*x maps A to 3*A and beta to 9. */
    unsigned char scaled_x[sizeof(n)] = {0}, alpha[sizeof(n)] = {0};
    unsigned char beta[sizeof(n)] = {0};
    scaled_x[sizeof(n) - 1] = 9;
    alpha[sizeof(n) - 2] = 1;
    alpha[sizeof(n) - 1] = 242;
    beta[sizeof(n) - 1] = 9;
    assert(polynomial_begin_translated_cubic(context, scaled_x, z, alpha, beta,
                                     210, 500, 210, 24) == POLYNOMIAL_OK);
    assert(polynomial_advance(context, 1, 1) == POLYNOMIAL_FACTOR);
    assert(context->event == 20 && mpz_cmp_ui(context->factor, 2111) == 0);

    /* The retained context switches from two coefficients back to a24. */
    assert(polynomial_begin(context, x, z, a24, 210, 500, 210, 24) == POLYNOMIAL_OK);
    assert(polynomial_advance(context, 1, 1) == POLYNOMIAL_COMPLETE);
    z[sizeof(n) - 1] = 0;
    assert(polynomial_begin_extended(context, x, z, a24, 210, 500, 210, 24, 3) == POLYNOMIAL_OK);
    assert(polynomial_advance(context, 1, 1) == POLYNOMIAL_SATURATED);
    assert(context->event == 32 && mpz_cmp_ui(context->factor, 0) == 0);
    z[sizeof(n) - 2] = 8;
    z[sizeof(n) - 1] = 63;
    assert(polynomial_begin_extended(context, x, z, a24, 210, 500, 210, 24, 3) == POLYNOMIAL_OK);
    assert(polynomial_advance(context, 1, 1) == POLYNOMIAL_FACTOR);
    assert(context->event == 30 && mpz_cmp_ui(context->factor, 2111) == 0);
    polynomial_destroy(context);
}

static void test_short_root_projection(void)
{
    /* Reuse both owners across a shorter reciprocal and a full reciprocal,
     * then back again. The cubic witness is the factor from the root product. */
    const unsigned char n[] = {0x01, 0x07, 0xdf, 0xff, 0xff, 0xff, 0xff, 0xff, 0xf7, 0xc1};
    unsigned char x[sizeof(n)] = {0}, z[sizeof(n)] = {0}, a24[sizeof(n)] = {0};
    x[sizeof(n) - 1] = 3;
    z[sizeof(n) - 1] = 1;
    a24[sizeof(n) - 1] = 42;
    const uint32_t blocks[] = {24, 1, 24};
    for (unsigned scaled = 0; scaled <= 1; scaled++) {
        const polynomial_options options = {.evaluation = scaled, .middle_cutoff = 32, .decode_window = 1};
        polynomial_context *control = polynomial_create(n, sizeof(n), &options, NULL, NULL);
        polynomial_context *shortened = polynomial_create(n, sizeof(n), &options, NULL, NULL);
        assert(control && shortened);
        assert(polynomial_execution(control, POLYNOMIAL_RNS_MODE) == POLYNOMIAL_OK);
        assert(polynomial_execution(shortened, POLYNOMIAL_RNS_SHORT_ROOT_PROJECTION_MODE) == POLYNOMIAL_OK);
        for (unsigned i = 0; i < sizeof(blocks) / sizeof(*blocks); i++) {
            const bool eligible = scaled && blocks[i] == 24;
            uint64_t control_before = polynomial_counter(control, C_WORK);
            uint64_t short_before = polynomial_counter(shortened, C_WORK);
            assert(polynomial_begin_extended(control, x, z, a24, 210, 500, 210, blocks[i], 3) == POLYNOMIAL_OK);
            assert(polynomial_begin_extended(shortened, x, z, a24, 210, 500, 210, blocks[i], 3) == POLYNOMIAL_OK);
            assert(polynomial_advance(control, 2, 0) == POLYNOMIAL_OK);
            assert(polynomial_advance(shortened, 2, 0) == POLYNOMIAL_OK);
            assert(control->inverse.length == 25 && shortened->inverse.length == (eligible ? 3u : 25u));
            assert(control->h.length == 3 && shortened->h.length == control->h.length);
            for (size_t j = 0; j < control->h.length; j++)
                assert(mpz_cmp(control->h.v[j], shortened->h.v[j]) == 0);
            assert(polynomial_advance(control, 0, 1) == POLYNOMIAL_FACTOR);
            assert(polynomial_advance(shortened, 0, 1) == POLYNOMIAL_FACTOR);
            assert(control->event == 20 && shortened->event == control->event);
            assert(mpz_cmp_ui(control->factor, 2111) == 0);
            assert(mpz_cmp(control->factor, shortened->factor) == 0);
            uint64_t control_work = polynomial_counter(control, C_WORK) - control_before;
            uint64_t short_work = polynomial_counter(shortened, C_WORK) - short_before;
            assert(eligible ? short_work < control_work : short_work == control_work);
        }
        polynomial_destroy(shortened);
        polynomial_destroy(control);
    }
}

static void check_dickson_seed_nonunit(const unsigned char *n, size_t width)
{
    /* x=102 is 1 modulo 101. Doubling reaches two-torsion modulo
     * 101 while the same point remains finite modulo 1009. */
    enum { max_width = 5 * sizeof(mp_limb_t) };
    unsigned char x[max_width] = {0}, z[max_width] = {0}, a24[max_width] = {0};
    assert(width && width <= sizeof(x));
    x[width - 1] = 102;
    z[width - 1] = 1;
    a24[width - 1] = 2;
    const polynomial_options options = {.middle_cutoff = 32};
    polynomial_context *context = polynomial_create(n, width, &options, NULL, NULL);
    assert(context);
    assert(polynomial_begin_extended(context, x, z, a24, 210, 500, 210, 24, 3) == POLYNOMIAL_OK);
    assert(polynomial_advance(context, 1, 1) == POLYNOMIAL_FACTOR);
    assert(!context->ready && context->next == context->first);
    assert(context->event == 30 && context->event_a == 1);
    assert(mpz_cmp_ui(context->factor, 101) == 0);
    polynomial_destroy(context);
}

static void test_dickson_seed_nonunit(void)
{
    const unsigned char n[] = {0x01, 0x8e, 0x15};
    check_dickson_seed_nonunit(n, sizeof(n));

    /* Keep the same two residue fields at a width that uses the
     * integrated products in the ARM64 polynomial image. */
    mpz_t wide;
    mpz_init(wide);
    mpz_ui_pow_ui(wide, 1009, 26);
    mpz_mul_ui(wide, wide, 101);
    assert(mpz_size(wide) == 5 && mpz_sizeinbase(wide, 2) <= 5 * GMP_NUMB_BITS - 4);
    unsigned char expanded[5 * sizeof(mp_limb_t)];
    size_t width;
    mpz_export(expanded, &width, 1, 1, 1, 0, wide);
    check_dickson_seed_nonunit(expanded, width);
    mpz_clear(wide);
}

typedef struct {
    unsigned calls;
    unsigned long alpha, beta;
    bool pending;
} translated_fixture;

static ref_source_status translated_curve(void *opaque, size_t index,
    mpz_ptr x, mpz_ptr z, mpz_ptr alpha, mpz_ptr beta, mpz_ptr factor)
{
    (void)factor;
    translated_fixture *fixture = opaque;
    ++fixture->calls;
    if (fixture->pending && fixture->calls == 1) {
        assert(index == 0);
        return REF_SOURCE_PENDING;
    }
    assert(index == fixture->calls - 1 - fixture->pending);
    mpz_set_ui(x, 12);
    mpz_set_ui(z, 3);
    mpz_set_ui(alpha, fixture->alpha);
    mpz_set_ui(beta, fixture->beta);
    return REF_SOURCE_CURVE;
}

static void test_translated_prac_headroom(void)
{
    mpz_t limit, n, value;
    mpz_inits(limit, n, value, NULL);
    gmp_randstate_t rng;
    gmp_randinit_default(rng);
    gmp_randseed_ui(rng, 74987);

    for (unsigned limbs = 4; limbs <= 6; ++limbs) {
        mpz_set_ui(limit, 0);
        mpz_setbit(limit, limbs * GMP_NUMB_BITS - 6);
        for (unsigned above_limit = 0; above_limit < 2; ++above_limit) {
            if (above_limit) {
                mpz_nextprime(n, limit);
            } else {
                mpz_sub_ui(n, limit, 1);
                while (!mpz_probab_prime_p(n, 25)) mpz_sub_ui(n, n, 2);
            }
            ref_modulus mod;
            assert(ref_modulus_init(&mod, n) && mod.size == limbs);
            assert((mpz_cmp(n, limit) > 0) == above_limit);

            unsigned checked = 0;
            for (uint32_t j = 1; j <= 96; ++j) {
                uint32_t scalar = (UINT32_C(2654435761) * j) | 1;
                unsigned char program[REF_PRAC_MAX], packed[(REF_PRAC_MAX + 2) / 2] = {0};
                unsigned length = ref_prac_compile(scalar, 0, program);
                if (!length) continue;

                /* Start on the high nibble to exercise an unaligned plan offset. */
                for (unsigned k = 0; k < length; ++k) {
                    unsigned offset = k + 1;
                    unsigned opcode = (program[k] & ~REF_PRAC_REVERSE) |
                                      ((program[k] & REF_PRAC_REVERSE) >> 4);
                    packed[offset / 2] |= (unsigned char)(opcode << (4 * (offset & 1)));
                }
                ref_point point;
                ref_translated_curve curve;
                ref_residue *values[] = {&point.x, &point.z, &curve.alpha, &curve.beta};
                for (size_t k = 0; k < sizeof(values) / sizeof(*values); ++k) {
                    mpz_urandomm(value, rng, n);
                    assert(ref_encode(values[k], value, &mod));
                }

                ref_point expected, actual = point;
                ref_translated_multiply(&expected, &point, scalar, &curve, &mod);
                assert(ref_translated_prac_packed(&actual, &actual, packed, 1, length,
                                                   &curve, &mod));
                assert(mpn_cmp(actual.x.limb, mod.n.limb, limbs) < 0);
                assert(mpn_cmp(actual.z.limb, mod.n.limb, limbs) < 0);
                assert(!mpn_zero_p(actual.z.limb, limbs));
                assert(!mpn_zero_p(expected.z.limb, limbs));
                ref_mul(&expected.x, &expected.x, &actual.z, &mod);
                ref_mul(&actual.x, &actual.x, &expected.z, &mod);
                assert(mpn_cmp(expected.x.limb, actual.x.limb, limbs) == 0);
                ++checked;
            }
            assert(checked > 70);
        }
    }
    gmp_randclear(rng);
    mpz_clears(limit, n, value, NULL);
}

typedef struct {
    translated_fixture fixture;
    pthread_t owner;
} translated_team_fixture;

static ref_source_status translated_team_curve(void *opaque, size_t index,
    mpz_ptr x, mpz_ptr z, mpz_ptr alpha, mpz_ptr beta, mpz_ptr factor)
{
    translated_team_fixture *source = opaque;
    assert(pthread_equal(source->owner, pthread_self()));
    return translated_curve(&source->fixture, index, x, z, alpha, beta, factor);
}

static void test_team_translated_source(void)
{
    ref_team *team = ref_team_create(2);
    ref_batch *batch = ref_batch_create_capacity(3);
    ref_plan *plan = ref_plan_create_dickson3(210, 500, 210, 24, 0, 1);
    ref_plan *paired = ref_plan_create(11, 47);
    assert(team && batch && plan && paired);

    const unsigned char n_bytes[] = {0x0f, 0x42, 0x61};
    mpz_t n;
    mpz_init_set_ui(n, 1000033);
    translated_team_fixture source = {
        .fixture = {.alpha = 7, .beta = 1000033 - 35, .pending = true},
        .owner = pthread_self(),
    };
    ref_progress serial, parallel;
    assert(ref_team_begin_translated_source_bytes(team, paired, n_bytes, sizeof(n_bytes),
                                                   translated_team_curve, &source, 3) != 0);
    assert(ref_team_begin_translated_source_bytes(team, plan, n_bytes, sizeof(n_bytes),
                                                   translated_team_curve, &source, 3) == 0);
    assert(ref_team_step(team, 1, 5, &parallel) == REF_ECM_MORE);
    ref_team_cancel(team);
    assert(ref_team_step(team, 8, 5, &parallel) == REF_ECM_CANCELLED);
    assert(parallel.completed == 0 && parallel.actions == 1 && source.fixture.calls == 1);

    source.fixture.calls = 0;
    assert(ref_batch_begin_translated_source(batch, plan, n, translated_curve, &source.fixture, 3) == 0);
    ref_status status = REF_ECM_MORE;
    for (unsigned i = 0; status == REF_ECM_MORE && i < 200; ++i) {
        status = ref_batch_step(batch, 512, 5, &serial);
    }
    assert(status == REF_ECM_MISS && serial.completed == 3 && source.fixture.calls == 4);

    source.fixture.calls = 0;
    assert(ref_team_begin_translated_source_bytes(team, plan, n_bytes, sizeof(n_bytes),
                                                   translated_team_curve, &source, 3) == 0);
    status = REF_ECM_MORE;
    for (unsigned i = 0; status == REF_ECM_MORE && i < 200; ++i) {
        status = ref_team_step(team, 512, 5, &parallel);
    }
    assert(status == REF_ECM_MISS && source.fixture.calls == 4);
    assert(parallel.completed == serial.completed && parallel.saturated == serial.saturated);
    assert(parallel.actions == serial.actions && ref_team_peak_workers(team) == 2);
    assert(ref_team_wide_work(team) == ref_batch_wide_work(batch));
    assert(ref_team_discarded_actions(team) == 0 && ref_team_discarded_wide_work(team) == 0);

    /* A setup factor stops admissions within the current wave. */
    const unsigned char composite = 35;
    source.fixture = (translated_fixture){.alpha = 5};
    assert(ref_team_begin_translated_source_bytes(team, plan, &composite, 1,
                                                   translated_team_curve, &source, 3) == 0);
    assert(ref_team_step(team, 32, 5, &parallel) == REF_ECM_FACTOR);
    unsigned char factor[REF_INTEGER_BYTES];
    assert(ref_team_factor_bytes(team, factor) == 1 && factor[0] == 5);
    assert(parallel.factor_stage == 0 && parallel.outcome_curve == 0);
    assert(parallel.completed == 1 && parallel.actions == 1 && source.fixture.calls == 1);
    assert(ref_team_peak_workers(team) == 0);

    const uint64_t sigma = 7;
    const unsigned char ordinary_n[] = {2, 27, 249};
    assert(ref_team_begin_bytes(team, paired, ordinary_n, sizeof(ordinary_n), &sigma, 1) == 0);
    assert(ref_team_step(team, 32, 5, &parallel) == REF_ECM_FACTOR && source.fixture.calls == 1);
    assert(ref_team_factor_bytes(team, factor) == 1 && factor[0] == 137);
    ref_team_destroy(team);
    ref_batch_destroy(batch);
    ref_plan_destroy(plan);
    ref_plan_destroy(paired);
    mpz_clear(n);
}

static void test_translated_source(void)
{
    ref_batch *batch = ref_batch_create_capacity(2);
    ref_plan *paired = ref_plan_create(11, 47);
    ref_plan *ladder = ref_plan_create_dickson3(210, 500, 210, 24, 0, 0);
    ref_plan *prac = ref_plan_create_dickson3(210, 500, 210, 24, 0, 1);
    assert(batch && paired && ladder && prac);
    mpz_t n, x, z, alpha, beta;
    mpz_inits(n, x, z, alpha, beta, NULL);
    mpz_set_ui(n, 1000033);
    const ref_plan *plans[] = {ladder, prac};
    ref_progress progress;
    translated_fixture fixture = {.alpha = 7, .beta = 1000033 - 35, .pending = true};
    assert(ref_batch_begin_translated_source(batch, paired, n, translated_curve,
                                              &fixture, 1) != 0);
    assert(ref_batch_begin_translated_source(batch, prac, n, translated_curve,
                                              &fixture, 1) == 0);
    assert(ref_batch_step(batch, 1, 5, &progress) == REF_ECM_MORE);
    ref_batch_cancel(batch);
    assert(ref_batch_step(batch, 1, 5, &progress) == REF_ECM_CANCELLED);
    assert(progress.completed == 0 && progress.actions == 1 && fixture.calls == 1);

    for (size_t plan = 0; plan < sizeof(plans) / sizeof(*plans); ++plan) {
        fixture.calls = 0;
        assert(ref_batch_begin_translated_source(batch, plans[plan], n,
                                                  translated_curve, &fixture, 2) == 0);
        assert(ref_batch_step(batch, 1, 5, &progress) == REF_ECM_MORE);
        assert(progress.completed == 0 && fixture.calls == 1);
        for (unsigned i = 0; !batch->two_ready && i < 200; ++i) {
            assert(ref_batch_step(batch, 1, 5, &progress) == REF_ECM_MORE);
        }
        assert(ref_batch_stage_one(batch, x, z, alpha) != 0);
        assert(ref_batch_translated_stage_one(batch, x, x, alpha, beta) != 0);
        assert(ref_batch_translated_stage_one(batch, x, z, alpha, beta) == 0);
        assert(mpz_cmp_ui(alpha, fixture.alpha) == 0 && mpz_cmp_ui(beta, fixture.beta) == 0);

        /* Affine tangent/chord multiplication of (4,6) by lcm(1..210)
         * on y²=x(x²+7*x-35) gives x=55404 modulo 1000033. */
        assert(mpz_invert(z, z, n));
        mpz_mul(x, x, z);
        mpz_mod(x, x, n);
        assert(mpz_cmp_ui(x, 55404) == 0);
        ref_status status = REF_ECM_MORE;
        for (unsigned i = 0; status == REF_ECM_MORE && i < 200; ++i) {
            status = ref_batch_step(batch, 32, 5, &progress);
        }
        assert(status == REF_ECM_MISS && progress.completed == 2 && fixture.calls == 3);
        assert(ref_batch_wide_work(batch) > 0);
    }

    mpz_set_ui(n, 35);
    fixture = (translated_fixture){.alpha = 5, .beta = 0};
    assert(ref_batch_begin_translated_source(batch, prac, n, translated_curve,
                                              &fixture, 1) == 0);
    assert(ref_batch_step(batch, 1, 5, &progress) == REF_ECM_FACTOR);
    assert(progress.completed == 1 && progress.actions == 1 && progress.factor_stage == 0);
    assert(ref_batch_factor(batch, x) == 0 && mpz_cmp_ui(x, 5) == 0);

    fixture = (translated_fixture){.alpha = 7, .beta = 35};
    assert(ref_batch_begin_translated_source(batch, prac, n, translated_curve,
                                              &fixture, 1) == 0);
    assert(ref_batch_step(batch, 1, 5, &progress) == REF_ECM_ERROR);
    assert(progress.completed == 0 && progress.actions == 1);

    const uint64_t sigma = 7;
    mpz_set_ui(n, 137 * 1009);
    assert(ref_batch_begin(batch, paired, n, &sigma, 1) == 0);
    assert(ref_batch_step(batch, 32, 5, &progress) == REF_ECM_FACTOR);
    assert(ref_batch_factor(batch, x) == 0 && mpz_cmp_ui(x, 137) == 0 && fixture.calls == 1);
    ref_batch_destroy(batch);
    ref_plan_destroy(paired);
    ref_plan_destroy(ladder);
    ref_plan_destroy(prac);
    mpz_clears(n, x, z, alpha, beta, NULL);
}

static int interrupt_polynomial(void *opaque)
{
    return ref_batch_wide_work(opaque) > 100;
}

static void test_wide_batch(void)
{
    ref_plan *plan = ref_plan_create_wide(2000, 55000, 210, 24);
    ref_batch *batch = ref_batch_create();
    assert(ref_wide_supported() && plan && batch);
    assert(ref_wide_geometry(250000, 130000000, 30030, 2160) == 0);
    assert(ref_wide_geometry(2000, 51000, 210, 25) != 0);
    assert(ref_batch_set_poll(batch, interrupt_polynomial, batch) == 0);

    mpz_t n;
    mpz_init_set_str(n, "440054034826859056921224347106145832973598799449799064289819", 10);
    uint64_t sigma = UINT64_C(5157293332585384241);
    assert(ref_batch_begin(batch, plan, n, &sigma, 1) == 0);
    assert(ref_batch_set_poll(batch, NULL, NULL) != 0);

    ref_progress progress;
    ref_status status = REF_ECM_MORE;
    for (unsigned i = 0; status == REF_ECM_MORE && i < 500; ++i) {
        status = ref_batch_step(batch, 32, 4, &progress);
    }
    assert(status == REF_ECM_CANCELLED);
    assert(progress.actions > 0 && progress.completed == 0);
    assert(ref_batch_wide_work(batch) > 100);

    ref_batch_abandon(batch);
    ref_batch_destroy(batch);
    ref_plan_destroy(plan);
    mpz_clear(n);
}

typedef struct {
    pthread_t caller;
    unsigned count;
} team_poll_state;

static int stop_waiting_team(void *opaque)
{
    team_poll_state *seen = opaque;
    assert(pthread_equal(pthread_self(), seen->caller));
    ++seen->count;
    return 1;
}

static void test_wide_team_drains_a_polled_stop(bool prac)
{
    ref_plan *plan = prac ?
        ref_plan_create_prac(1000000, 800000000, REF_WHEEL, 60060, 5760, REF_WIDE_RNS) :
        ref_plan_create_wide(1000000, 800000000, 60060, 5760);
    ref_team *team = ref_team_create(2);
    assert(plan && team);
    team_poll_state seen = {.caller = pthread_self()};
    assert(ref_team_set_poll(team, stop_waiting_team, &seen) == 0);

    const unsigned char n[] = {0x02, 0x38, 0x34, 0x2f, 0x04, 0xb2, 0x3e, 0x87,
                               0x76, 0xbd, 0x67, 0x6c, 0x93, 0x1b, 0x5e, 0x66,
                               0xa9, 0x62, 0x1e, 0xa3, 0x95, 0x49, 0x09, 0x8f,
                               0xe8, 0x95, 0xef, 0xb5, 0xa7, 0x21, 0x3b, 0xc1,
                               0xac, 0x35};
    const uint64_t sigmas[] = {UINT64_C(5157293332585384241),
                               UINT64_C(6932059009531459313)};
    assert(ref_team_begin_bytes(team, plan, n, sizeof(n), sigmas, 2) == 0);
    assert(ref_team_set_poll(team, NULL, NULL) != 0);
    ref_progress progress;
    assert(ref_team_step(team, 65536, 10, &progress) == REF_ECM_CANCELLED);
    assert(seen.count == 1 && progress.actions && progress.actions <= 65536 &&
           !progress.completed);
    assert(ref_team_set_poll(team, NULL, NULL) == 0);
    ref_team_destroy(team);
    ref_plan_destroy(plan);
}
#endif

int main(void)
{
    test_residues();
    test_point_radix();
#ifdef FACTOR_REFERENCE_ECM_SHORT4_H
    test_short_point_radix();
#endif
    test_last_ladder_bit();
    test_prac_programs();
    test_prac_uses_redundant_range_only_with_headroom();
#ifdef REF_ARM64_PRAC
    test_prac_first_row();
#endif
    test_prac_retry_is_a_separate_action();
    test_paired_plan(210);
    test_paired_plan(630);
    test_paired_plan(2310);
    test_batch();
    test_mapped_batch();
    test_curve_source();
    test_team();
    test_team_curve_source();
#ifdef REF_WITH_POLYNOMIAL
    test_direct_polynomial_inverse();
    test_direct_polynomial_evaluation();
    test_compact_polynomial_tree();
    test_rns_polynomial_window(POLYNOMIAL_RNS_MODE);
    test_rns_polynomial_window(POLYNOMIAL_RNS_RADIX4_MODE);
    test_rns_polynomial_window(POLYNOMIAL_RNS_MONTGOMERY_CRT_MODE);
    test_late_short_rns_window();
#ifdef REF_SHORT_32K_PRODUCTS
    test_short_32k_products();
#endif
#ifdef REF_CUBIC_CURSOR_32K
    for (size_t width = 30; width <= 32; ++width) test_cubic_cursor(width);
#endif
    test_shared_rns_tables();
    test_rebound_wheel_geometry();
    test_dickson_continuation();
    test_short_root_projection();
    test_dickson_seed_nonunit();
    test_translated_prac_headroom();
    test_translated_source();
    test_team_translated_source();
    test_wide_batch();
    test_wide_team_drains_a_polled_stop(false);
    test_wide_team_drains_a_polled_stop(true);
#endif
    return EXIT_SUCCESS;
}
