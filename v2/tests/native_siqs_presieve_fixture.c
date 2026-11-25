/* Private admission of the actual initializer and recovery functions. */
#include "../qs/native/siqs/sieve.c"
#if !NQS_PRESIEVE_STORE_BYTES
#error "presieve fixture requires an explicit small-prime initializer"
#endif

uint32_t nqs_fixture_presieve_twos(void) {
    return NQS_PRESIEVE_POWER16 ? 4U : 1U;
}

int nqs_fixture_presieve6(uint8_t *output, const uint32_t *config,
                         const char *coefficients) {
    if (!output || !config || !coefficients) return 0;
    uint32_t length = config[0], blocks = config[1], threshold = config[2];
    uint32_t cutoff = config[3], q2 = config[4];
    if (!length || (length & 15) || !blocks || blocks > 8
        || length > blocks * 65536 || !threshold || threshold > 127
        || cutoff < 2 || cutoff > 1024 || q2 > 1) return 0;
    for (uint32_t i = 0; i < 3; ++i)
        if (!memchr(coefficients + 192 * i, 0, 192)) return 0;

    mpz_t values[3];
    for (uint32_t i = 0; i < 3; ++i) mpz_init(values[i]);
    int result = 0;
    for (uint32_t i = 0; i < 3; ++i)
        if (mpz_set_str(values[i], coefficients + 192 * i, 10)) goto finished;
    if (mpz_sgn(values[0]) <= 0) goto finished;
    fill_presieve_pattern(output, length, blocks, threshold, cutoff, q2,
        (uint32_t)mpz_fdiv_ui(values[0], NQS_PRESIEVE_MODULUS),
        (uint32_t)mpz_fdiv_ui(values[1], NQS_PRESIEVE_MODULUS),
        (uint32_t)mpz_fdiv_ui(values[2], NQS_PRESIEVE_MODULUS));
    result = NQS_PRESIEVE_STORE_BYTES;
finished:
    for (uint32_t i = 0; i < 3; ++i) mpz_clear(values[i]);
    return result;
}

int nqs_fixture_presieve6_recovery(const uint32_t *config, uint64_t *output) {
    if (!config || !output || config[0] < 2 || config[0] > 1024
        || !config[1] || config[1] > 127 || config[2] > 255
        || !config[3] || config[3] > 255) return 0;
    for (uint32_t i = 4; i < 7; ++i) if (config[i] > 255) return 0;
    uint32_t primes[4] = {2, 3, 5, 257};
    uint8_t logs[4] = {1, 2, 2, 8}, byte = (uint8_t)config[2];
    uint32_t roots[4] = {NQS_NONE, 0, 0, 0};
    uint64_t bitmap = 1;
    nqs_context ctx = {0};
    ctx.config.small_prime_cutoff = config[0];
    ctx.config.threshold = config[1];
    ctx.base.prime = primes; ctx.base.logp = logs;
    ctx.base.count = 4; ctx.base.medium = 3;
    while (ctx.base.small < 4 && primes[ctx.base.small] < config[0])
        ++ctx.base.small;
    ctx.base.score_min_log = ctx.base.small < 4
        ? 31U - (uint32_t)__builtin_clz(primes[ctx.base.small]) : 8;
    nqs_candidate candidate = {0};
    candidate.norm_bits = config[3];
    nqs_worker worker = {0};
    worker.ctx = &ctx; worker.candidates = &candidate;
    worker.candidate_count = worker.global_hits = worker.sparse = 1;
    worker.valid_reports = bitmap; worker.report_bits = &bitmap;
    worker.interval = &byte; worker.poly.root1 = roots;
    for (uint32_t i = 0; i < 3; ++i)
        if (config[4 + i] && (i < ctx.base.small || !i))
            candidate.factors[candidate.count++] = (nqs_factor){i, config[4 + i]};
    output[0] = small_credit(&worker, &candidate);
    for (uint32_t i = ctx.base.small; i < 3; ++i)
        if (i && config[4 + i])
            candidate.factors[candidate.count++] = (nqs_factor){i, config[4 + i]};
    output[2] = prepare_large_scores(&worker);
    output[1] = worker.remaining_scores[0];
    return NQS_PRESIEVE_STORE_BYTES;
}
