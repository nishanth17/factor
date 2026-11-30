#include "reduction.h"

#include <string.h>

_Static_assert(GMP_NUMB_BITS == 64 && GMP_NAIL_BITS == 0,
               "reference ECM requires 64-bit unpadded GMP limbs");

/* Montgomery arithmetic keeps residues scaled by the limb radix R.
 * A multiply cancels the low words with a multiple of N and needs at
 * most one final subtraction when its inputs are canonical. */
static void canonical(ref_residue *out, const mp_limb_t *low,
                      mp_limb_t high, const ref_modulus *mod)
{
    mp_size_t k = mod->size;
    if (high || mpn_cmp(low, mod->n.limb, k) >= 0) {
        mpn_sub_n(out->limb, low, mod->n.limb, k);
    } else if (out->limb != low) {
        memcpy(out->limb, low, (size_t)k * sizeof(*low));
    }
}

static void reduce(ref_residue *out, mp_limb_t *product, const ref_modulus *mod)
{
    mp_size_t k = mod->size;
    ref_reduce_product(product, mod);

    canonical(out, product + k, product[2 * k], mod);
}

void ref_add(ref_residue *out, const ref_residue *a, const ref_residue *b,
             const ref_modulus *mod)
{
    mp_limb_t high = mpn_add_n(out->limb, a->limb, b->limb, mod->size);
    canonical(out, out->limb, high, mod);
}

void ref_sub(ref_residue *out, const ref_residue *a, const ref_residue *b,
             const ref_modulus *mod)
{
    if (mpn_sub_n(out->limb, a->limb, b->limb, mod->size)) {
        mpn_add_n(out->limb, out->limb, mod->n.limb, mod->size);
    }
}

void ref_mul(ref_residue *out, const ref_residue *a, const ref_residue *b,
             const ref_modulus *mod)
{
    mp_limb_t product[2 * ECM_REF_MAX_LIMBS + 1];
    mpn_mul_n(product, a->limb, b->limb, mod->size);
    reduce(out, product, mod);
}

void ref_square(ref_residue *out, const ref_residue *a, const ref_modulus *mod)
{
    mp_limb_t product[2 * ECM_REF_MAX_LIMBS + 1];
    mpn_sqr(product, a->limb, mod->size);
    reduce(out, product, mod);
}

void ref_mul_dyadic(ref_residue *out, const ref_residue *a, mp_limb_t numerator,
                    const ref_modulus *mod)
{
    mp_size_t k = mod->size;
    mp_limb_t product[ECM_REF_MAX_LIMBS + 1];
    mp_limb_t high = mpn_mul_1(product, a->limb, k, numerator);

    /* Multiply by numerator / 2^64 in the unchanged residue domain.
     * One correction zeros the low limb. The quotient is below 2*N
     * because both correction coefficients fit in one limb. */
    mp_limb_t q = product[0] * mod->negative_inverse;
    mp_limb_t carry = mpn_addmul_1(product, mod->n.limb, k, q);
    product[k] = high + carry;
    canonical(out, product + 1, product[k] < high, mod);
}

static void load_words(ref_residue *out, mpz_srcptr value, mp_size_t k)
{
    size_t count = mpz_size(value);
    if (count) {
        memcpy(out->limb, mpz_limbs_read(value), count * sizeof(mp_limb_t));
    }
    memset(out->limb + count, 0, ((size_t)k - count) * sizeof(mp_limb_t));
}

static void store_words(mpz_ptr out, const ref_residue *value, mp_size_t k)
{
    mpz_import(out, (size_t)k, -1, sizeof(mp_limb_t), 0, 0, value->limb);
}

static bool modulus_init(ref_modulus *mod, mpz_srcptr n, size_t size)
{
    if (size > ECM_REF_MAX_LIMBS || mpz_cmp_ui(n, 3) < 0 || mpz_even_p(n)) {
        return false;
    }

    mod->size = (mp_size_t)size;
    load_words(&mod->n, n, mod->size);
    mod->prac_headroom = mod->n.limb[mod->size - 1] < ((mp_limb_t)1 << 60);
    if (mod->prac_headroom) {
        mpn_add_n(mod->twice_n.limb, mod->n.limb, mod->n.limb, mod->size);
    }

    /* The error squares under Newton iteration. The inverse starts correct
     * modulo 2 and six iterations give the inverse modulo 2^64. */
    mp_limb_t n0 = mod->n.limb[0];
    mp_limb_t inverse = 1;
    for (unsigned bits = 1; bits < GMP_NUMB_BITS; bits *= 2) {
        inverse *= 2 - n0 * inverse;
    }
    mod->negative_inverse = -inverse;

    mpz_t power;
    mpz_init(power);
    mpz_setbit(power, (mp_bitcnt_t)(2 * size * GMP_NUMB_BITS));
    mpz_mod(power, power, n);
    load_words(&mod->r_squared, power, mod->size);
    mpz_clear(power);

    const ref_residue one = {{1}};
    ref_mul(&mod->one, &one, &mod->r_squared, mod);
    return true;
}

bool ref_modulus_init(ref_modulus *mod, mpz_srcptr n)
{
    return modulus_init(mod, n, mpz_size(n));
}

#ifdef REF_PADDED_POINT_RADIX
bool ref_point_modulus_init(ref_modulus *mod, mpz_srcptr n)
{
    size_t size = mpz_size(n);
    /* A 253–256-bit modulus fits four words but has insufficient PRAC
     * headroom at R=2^256. One zero modulus word gives the point kernels
     * R=2^320. Recompute R^2 at that width for every curve import. */
    if (size == 4 && mpz_limbs_read(n)[3] >= ((mp_limb_t)1 << 60)) size = 5;
    return modulus_init(mod, n, size);
}
#endif

bool ref_encode(ref_residue *out, mpz_srcptr value, const ref_modulus *mod)
{
    if (mpz_sgn(value) < 0 || mpz_size(value) > (size_t)mod->size) {
        return false;
    }
    ref_residue ordinary;
    load_words(&ordinary, value, mod->size);
    if (mpn_cmp(ordinary.limb, mod->n.limb, mod->size) >= 0) {
        return false;
    }

    ref_mul(out, &ordinary, &mod->r_squared, mod);
    return true;
}

void ref_decode(mpz_ptr out, const ref_residue *value, const ref_modulus *mod)
{
    ref_residue ordinary;
    const ref_residue one = {{1}};
    ref_mul(&ordinary, value, &one, mod);
    store_words(out, &ordinary, mod->size);
}

void ref_gcd(mpz_ptr out, const ref_residue *value, mpz_srcptr n,
             const ref_modulus *mod)
{
    /* Multiplication by R preserves gcd with the odd modulus. */
    store_words(out, value, mod->size);
    mpz_gcd(out, out, n);
}
