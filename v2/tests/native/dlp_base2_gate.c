/* Admission-only access to the same helper called by native recovery. */
#include "../../qs/native/siqs/sieve.c"

int nqs_test_dlp_gate(void *opaque, uint64_t value) {
    nqs_context *ctx = opaque;
    if (!ctx || ctx->started || value <= ctx->base_square
        || value > ctx->dlp_bound
        || atomic_load_explicit(&ctx->stop, memory_order_relaxed)) return -1;
    return dlp_composite_candidate(ctx, value);
}

int nqs_test_dlp_predicate(uint64_t value) {
    return nqs_dlp_base2_prp(value);
}

int nqs_test_dlp_prime(uint64_t value) {
    return nqs_prime64(value);
}
