#include "residue_arm64_canonical.c"

bool ref_short4_point_modulus_init(ref_modulus *mod, mpz_srcptr n)
{
    size_t words = mpz_size(n);

    /* Choose the point radix once per bind, including after a quotient
     * reset. The shared initializer recomputes R^2 and Montgomery one. */
    return modulus_init(mod, n, words == 3 ? 4 : words);
}
