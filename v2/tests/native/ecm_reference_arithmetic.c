#include <assert.h>
#include <stdlib.h>

#include "../../ecm/reference_native/plan.h"
#include "../../ecm/reference_native/point.h"
#include "../../ecm/reference_native/residue.h"
#include "../../ecm/reference_native/team.h"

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

#ifdef REF_WITH_POLYNOMIAL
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
#endif

int main(void)
{
    test_residues();
    test_last_ladder_bit();
    test_paired_plan(210);
    test_paired_plan(630);
    test_paired_plan(2310);
    test_batch();
    test_team();
#ifdef REF_WITH_POLYNOMIAL
    test_wide_batch();
#endif
    return EXIT_SUCCESS;
}
