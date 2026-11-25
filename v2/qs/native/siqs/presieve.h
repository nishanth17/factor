#ifndef FACTOR_NATIVE_SIQS_PRESIEVE_H
#define FACTOR_NATIVE_SIQS_PRESIEVE_H

#if NQS_PRESIEVE_STORE_BYTES
static inline uint32_t presieved_weight(uint32_t prime, uint32_t cutoff,
                                         uint32_t exponent) {
    /* Two is never root-marked. Three is already marked at cutoff<=3. */
#if NQS_PRESIEVE_POWER16
    if (prime == 2) return exponent < 4 ? exponent : 4;
    return 2U * (prime == 3 && cutoff > 3);
#else
    (void)exponent;
    return prime == 2 ? 1U : 2U * (prime == 3 && cutoff > 3);
#endif
}

static inline void fill_presieve_pattern(uint8_t *output, size_t length,
    uint32_t blocks, uint32_t threshold, uint32_t cutoff, uint32_t q2,
    uint32_t a, uint32_t b, uint32_t c) {
#if NQS_PRESIEVE_POWER16
    uint8_t pattern[48];
    uint32_t origin = (48 - ((blocks * NQS_BLOCK) % 48)) % 48;
    uint32_t linear = q2 ? b : 2 * b;
    /* Residues and x are<48, so A*x*x+linear*x+C<=108288 fits u32.
     * Modulo16 determines min(v2(Q),4). Forcing bit4 makes ctz defined
     * and caps it at4, including when the actual norm is zero. */
    for (uint32_t index = 0; index < 48; ++index) {
        uint32_t x = (origin + index) % 48;
        uint32_t value = a * x * x + linear * x + c;
        uint32_t twos = (uint32_t)__builtin_ctz((value & 15U) | 16U);
        uint32_t weight = twos + 2U * (cutoff > 3 && value % 3 == 0);
        pattern[index] = (uint8_t)(threshold - weight);
    }
#else
    uint8_t period[6], pattern[48];
    uint32_t origin = (6 - ((blocks * NQS_BLOCK) % 6)) % 6;
    uint32_t linear = q2 ? b : 2 * b;
    /* Euclidean coefficient residues and x are<6. Even with linear=2B,
     * A*x*x+linear*x+C<=180; evaluation is exact in u32. */
    for (uint32_t index = 0; index < 6; ++index) {
        uint32_t x = (origin + index) % 6;
        uint32_t value = (a * x * x + linear * x + c) % 6;
        uint32_t weight = !(value & 1) + 2U * (cutoff > 3 && value % 3 == 0);
        period[index] = (uint8_t)(threshold - weight);
    }
    for (uint32_t index = 0; index < 48; ++index)
        pattern[index] = period[index % 6];
#endif

    size_t at = 0;
#if NQS_NEON
    uint8x16_t first = vld1q_u8(pattern);
    uint8x16_t second = vld1q_u8(pattern + 16);
    uint8x16_t third = vld1q_u8(pattern + 32);
#if NQS_PRESIEVE_STORE_BYTES == 192
    for (; length - at >= 192; at += 192) {
        vst1q_u8(output + at, first);
        vst1q_u8(output + at + 16, second);
        vst1q_u8(output + at + 32, third);
        vst1q_u8(output + at + 48, first);
        vst1q_u8(output + at + 64, second);
        vst1q_u8(output + at + 80, third);
        vst1q_u8(output + at + 96, first);
        vst1q_u8(output + at + 112, second);
        vst1q_u8(output + at + 128, third);
        vst1q_u8(output + at + 144, first);
        vst1q_u8(output + at + 160, second);
        vst1q_u8(output + at + 176, third);
    }
#endif
    for (; length - at >= 48; at += 48) {
        vst1q_u8(output + at, first);
        vst1q_u8(output + at + 16, second);
        vst1q_u8(output + at + 32, third);
    }
    /* Registered interval lengths are multiples of16. Only16/32 may remain;
     * every vector is wholly inside the owned interval, including the tail. */
    if (at < length) vst1q_u8(output + at, first);
    if (length - at == 32) vst1q_u8(output + at + 16, second);
#else
    for (; length - at >= 48; at += 48) memcpy(output + at, pattern, 48);
    if (at < length) memcpy(output + at, pattern, length - at);
#endif
}
#endif

static inline void initialize_interval(nqs_worker *w, uint32_t width) {
#if NQS_PRESIEVE_STORE_BYTES
    /* Read the current native polynomial once. fdiv handles centered B/C;
     * direct Q(x) evaluation also covers repeated roots and primes dividing A.
     * No root exception table, Python conversion or heap owner is needed. */
    fill_presieve_pattern(w->interval, width, w->ctx->config.blocks,
        w->ctx->config.threshold, w->ctx->config.small_prime_cutoff, w->poly.q2,
        (uint32_t)mpz_fdiv_ui(w->poly.a, NQS_PRESIEVE_MODULUS),
        (uint32_t)mpz_fdiv_ui(w->poly.b, NQS_PRESIEVE_MODULUS),
        (uint32_t)mpz_fdiv_ui(w->poly.c, NQS_PRESIEVE_MODULUS));
#else
    memset(w->interval, w->ctx->config.threshold, width);
#endif
}

#endif
