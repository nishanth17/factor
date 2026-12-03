#include "internal.h"
#include <string.h>

#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#define POLYNOMIAL_NEON 1
#else
#define POLYNOMIAL_NEON 0
#endif

/* The limb codec is deliberately restricted to this admitted representation.
 * Other GMP targets keep the original import/export and scalar tree path. */
#if GMP_NUMB_BITS == 64 && GMP_NAIL_BITS == 0 && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
#define POLYNOMIAL_LIMB_CODEC 1
#else
#define POLYNOMIAL_LIMB_CODEC 0
#endif

unsigned polynomial_simd_capabilities(void)
{
    return POLYNOMIAL_LIMB_CODEC ? (5u | (POLYNOMIAL_NEON ? 2u : 0u)) : 0u;
}

int polynomial_execution(polynomial_context *c, unsigned mode)
{
    if (!c || mode > POLYNOMIAL_RNS_SHORT_ROOT_PROJECTION_MODE) return POLYNOMIAL_INVALID;
    if (atomic_exchange(&c->busy, 1)) return POLYNOMIAL_BUSY;
    if (c->begun) {
        atomic_store(&c->busy, 0);
        return POLYNOMIAL_INVALID;
    }
    c->execution = mode;
    if (mode && (!POLYNOMIAL_LIMB_CODEC || ((mode == 2 || mode == 4 || mode == 5) && !POLYNOMIAL_NEON)))
        c->counts[C_SIMD_FALLBACK]++;
    atomic_store(&c->busy, 0);
    return POLYNOMIAL_OK;
}

int polynomial_codec_enabled(const polynomial_context *c)
{
    return POLYNOMIAL_LIMB_CODEC && (c->execution == 1 || c->execution == 2 ||
                             c->execution == 5 || c->execution >= POLYNOMIAL_DIRECT_MODE);
}

int polynomial_direct_slots(const polynomial_context *c)
{
    return POLYNOMIAL_LIMB_CODEC && c->execution >= POLYNOMIAL_DIRECT_MODE;
}

int polynomial_roots_enabled(const polynomial_context *c)
{
    return POLYNOMIAL_LIMB_CODEC && (c->execution == 3 || c->execution == 4 || c->execution == 5);
}

/* Keep this C implementation as a compiler-vectorization comparator. The
 * generated code, not the loop spelling, determines its actual SIMD coverage. */
__attribute__((noinline))
static void bytes_c(unsigned char *restrict out,
                       const unsigned char *restrict in, size_t bytes, unsigned reverse)
{
    size_t i;
    if (reverse) {
        for (i = 0; i < bytes; i++) out[i] = in[bytes - 1 - i];
    } else {
        for (i = 0; i < bytes; i++) out[i] = in[i];
    }
}

__attribute__((noinline))
static void bytes_neon(unsigned char *restrict out,
                          const unsigned char *restrict in, size_t bytes, unsigned reverse)
{
    size_t i = 0;
#if POLYNOMIAL_NEON
    for (; i + 16 <= bytes; i += 16) {
        uint8x16_t value = vld1q_u8(in + (reverse ? bytes - i - 16 : i));
        if (reverse) {
            value = vrev64q_u8(value);
            value = vextq_u8(value, value, 8);
        }
        vst1q_u8(out + i, value);
    }
#endif
    for (; i < bytes; i++) out[i] = in[reverse ? bytes - 1 - i : i];
}

int polynomial_codec_bytes(unsigned mode, unsigned reverse, unsigned char *out,
                    const unsigned char *in, size_t bytes)
{
    uintptr_t a = (uintptr_t)out, b = (uintptr_t)in;
    if (mode > 1 || reverse > 1 || (!out && bytes) || (!in && bytes) ||
        bytes > UINTPTR_MAX - a || bytes > UINTPTR_MAX - b) return POLYNOMIAL_INVALID;
    /* Restrict-qualified kernels require disjoint buffers. Reject exact and
     * partial alias before writing; all native owners provide disjoint storage. */
    if (bytes && a < b + bytes && b < a + bytes) return POLYNOMIAL_INVALID;
    if (mode && POLYNOMIAL_NEON) bytes_neon(out, in, bytes, reverse);
    else bytes_c(out, in, bytes, reverse);
    return POLYNOMIAL_OK;
}

static void copy_bytes(polynomial_context *c, unsigned char *out,
                         const unsigned char *in, size_t bytes, unsigned reverse)
{
    unsigned neon = c->execution == 2 || c->execution == 5;
    if (neon && POLYNOMIAL_NEON) {
        bytes_neon(out, in, bytes, reverse);
        c->counts[C_CODEC_NEON_BLOCKS] += bytes / 16;
        c->counts[reverse ? C_CODEC_BE_NEON_BLOCKS : C_CODEC_LE_NEON_BLOCKS] += bytes / 16;
        c->counts[C_CODEC_TAIL] += bytes % 16;
    } else {
        bytes_c(out, in, bytes, reverse);
        c->counts[C_CODEC_C_BYTES] += bytes;
        if (neon) c->counts[C_SIMD_FALLBACK]++;
    }
}

int polynomial_store_bytes(polynomial_context *c, unsigned char *out,
                     const mpz_t value, size_t bytes, unsigned reverse)
{
    if (mpz_sgn(value) < 0 || bytes > mpz_size(value) * sizeof(mp_limb_t) ||
        !polynomial_codec_enabled(c)) return c->error = POLYNOMIAL_INVALID;
    if (bytes) copy_bytes(c, out, (const unsigned char *)mpz_limbs_read(value), bytes, reverse);
    return POLYNOMIAL_OK;
}

int polynomial_load_bytes(polynomial_context *c, mpz_t out,
                    const unsigned char *in, size_t bytes, unsigned reverse)
{
    size_t limbs = (bytes + sizeof(mp_limb_t) - 1) / sizeof(mp_limb_t);
    mp_limb_t *target;
    if (!polynomial_codec_enabled(c)) return c->error = POLYNOMIAL_INVALID;
    if (!limbs) { mpz_set_ui(out, 0); return POLYNOMIAL_OK; }
    target = mpz_limbs_write(out, limbs);
    /* Initialize the high padding bytes; never import uninitialized scratch. */
    target[limbs - 1] = 0;
    copy_bytes(c, (unsigned char *)target, in, bytes, reverse);
    while (limbs && !target[limbs - 1]) limbs--;
    mpz_limbs_finish(out, limbs);
    return POLYNOMIAL_OK;
}

/* polynomial consumer prototype for native arithmetic-owned reusable
 * multiprecision subtraction: two independent canonical roots, limb-major
 * [8][2], n <= 512 bits. Borrow propagates along limbs and never between
 * the two coefficient lanes. */
__attribute__((noinline))
static unsigned roots_c(uint64_t out[restrict 8][2], const uint64_t in[restrict 8][2],
                          const uint64_t modulus[restrict 8], size_t words)
{
    size_t i, lane;
    uint64_t borrow[2] = {0, 0};
    for (i = 0; i < words; i++) {
        for (lane = 0; lane < 2; lane++) {
            uint64_t t = modulus[i] - in[i][lane];
            out[i][lane] = t - borrow[lane];
            borrow[lane] = (modulus[i] < in[i][lane]) | (t < borrow[lane]);
        }
    }
    return (unsigned)(borrow[0] | borrow[1]);
}

__attribute__((noinline))
static unsigned roots_neon(uint64_t out[8][2], const uint64_t in[8][2],
                             const uint64_t modulus[8], size_t words)
{
#if POLYNOMIAL_NEON
    size_t i;
    uint64x2_t borrow = vdupq_n_u64(0), one = vdupq_n_u64(1);
    for (i = 0; i < words; i++) {
        uint64x2_t n = vdupq_n_u64(modulus[i]);
        uint64x2_t x = vld1q_u64(in[i]);
        uint64x2_t t = vsubq_u64(n, x);
        uint64x2_t value = vsubq_u64(t, borrow);
        borrow = vandq_u64(vorrq_u64(vcltq_u64(n, x), vcltq_u64(t, borrow)), one);
        vst1q_u64(out[i], value);
    }
    return (unsigned)(vgetq_lane_u64(borrow, 0) | vgetq_lane_u64(borrow, 1));
#else
    return roots_c(out, in, modulus, words);
#endif
}

/* The leaves of the product tree are X-root. Transpose two roots into
 * limb-major lanes so both modular subtractions can run in parallel.
 * Borrow still propagates from lower to higher limbs within each lane. */
int polynomial_negate_roots(polynomial_context *c, polynomial_poly *out, const polynomial_poly *roots)
{
    size_t i, j, lane, size, words = mpz_size(c->n);
    uint64_t input[8][2], result[8][2], modulus[8] = {0};
    const mp_limb_t *source;
    mp_limb_t *target;
    unsigned neon = c->execution == 4 || c->execution == 5;
    if (out == roots || polynomial_resize(c, out, roots->length))
        return c->error = c->error ? c->error : POLYNOMIAL_INVALID;
    for (i = 0; i < roots->length; i++)
        if (mpz_sgn(roots->v[i]) < 0 || mpz_cmp(roots->v[i], c->n) >= 0)
            return c->error = POLYNOMIAL_INVALID;
    if (!polynomial_roots_enabled(c)) {
        for (i = 0; i < roots->length; i++) {
            if (polynomial_check(c)) return c->error;
            mpz_neg(out->v[i], roots->v[i]);
            mpz_mod(out->v[i], out->v[i], c->n);
            c->counts[C_WORK] += words;
        }
        return POLYNOMIAL_OK;
    }
    if (words > 8) return c->error = POLYNOMIAL_INVALID;
    source = mpz_limbs_read(c->n);
    for (j = 0; j < words; j++) modulus[j] = source[j];
    for (i = 0; i + 1 < roots->length; i += 2) {
        if (polynomial_check(c)) return c->error;
        for (lane = 0; lane < 2; lane++) {
            source = mpz_limbs_read(roots->v[i + lane]);
            size = mpz_size(roots->v[i + lane]);
            for (j = 0; j < words; j++) input[j][lane] = j < size ? source[j] : 0;
        }
        if ((neon ? roots_neon : roots_c)(result, input, modulus, words))
            return c->error = POLYNOMIAL_INVALID;
        for (lane = 0; lane < 2; lane++) {
            if (!mpz_sgn(roots->v[i + lane])) { mpz_set_ui(out->v[i + lane], 0); continue; }
            target = mpz_limbs_write(out->v[i + lane], words);
            for (j = 0; j < words; j++) target[j] = result[j][lane];
            size = words;
            while (size && !target[size - 1]) size--;
            mpz_limbs_finish(out->v[i + lane], size);
        }
        c->counts[neon && POLYNOMIAL_NEON ? C_ROOT_NEON_PAIRS : C_ROOT_C_PAIRS]++;
        c->counts[C_WORK] += 2 * words;
    }
    if (i < roots->length) {
        if (mpz_sgn(roots->v[i])) mpz_sub(out->v[i], c->n, roots->v[i]);
        else mpz_set_ui(out->v[i], 0);
        c->counts[C_ROOT_TAILS]++;
        c->counts[C_WORK] += words;
    }
    return POLYNOMIAL_OK;
}
