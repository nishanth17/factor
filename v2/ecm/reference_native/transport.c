#include "transport.h"

#include "curve.h"

unsigned ref_abi(void)
{
    return 1;
}

const char *ref_gmp_version(void)
{
    return gmp_version;
}

/* Import the unsigned modulus once at the foreign-function boundary.
 * The stepper keeps residues in its native Montgomery representation. */
int ref_batch_begin_bytes(ref_batch *batch, const ref_plan *plan,
                          const unsigned char *n, size_t nbytes,
                          const uint64_t *sigmas, size_t count)
{
    if (!n || nbytes == 0 || nbytes > REF_INTEGER_BYTES || !n[0]) {
        return -1;
    }
    mpz_t modulus;
    mpz_init(modulus);
    mpz_import(modulus, nbytes, 1, 1, 1, 0, n);
    int result = ref_batch_begin(batch, plan, modulus, sigmas, count);
    mpz_clear(modulus);
    return result;
}

size_t ref_batch_factor_bytes(const ref_batch *batch,
                              unsigned char out[REF_INTEGER_BYTES])
{
    if (!batch || !out || batch->status != REF_ECM_FACTOR) {
        return 0;
    }
    size_t count;
    mpz_export(out, &count, 1, 1, 1, 0, batch->factor);
    return count;
}
