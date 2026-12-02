#ifndef FACTOR_F3_NATIVE_H
#define FACTOR_F3_NATIVE_H

#include <stddef.h>
#include <stdint.h>

/* Public transport uses fixed-width unsigned big-endian residues. Packing
 * inside GMP uses explicitly separate little-endian coefficient slots. */
typedef struct f3_context f3_context;
typedef struct f3_rns_tables f3_rns_tables;
typedef int (*f3_poll)(void *opaque);

typedef struct f3_options {
    unsigned evaluation, products, packing, tree_layout;
    unsigned monic_products, decode_window, giant_reuse;
    unsigned selective_normalization, tight_inverse, target_inverse;
    unsigned crop_windows, prune_clipped, monic_windows, small_kernels;
    unsigned evaluation_block_size, middle_cutoff;
    uint64_t packed_cache_bytes;
} f3_options;

enum {
    F3_OK = 0, F3_FACTOR = 1, F3_COMPLETE = 2, F3_SATURATED = 3,
    F3_INVALID = -1, F3_ALLOC = -2, F3_CANCELLED = -3,
    F3_BUSY = -4, F3_BUILD = -5
};

enum {
    F3_MUL = 0, F3_WINDOW = 1, F3_MONIC = 2, F3_INVERSE = 3,
    F3_REMAINDER = 4, F3_EVALUATE = 5, F3_NEGATE = 6
};

enum { F3_TREE_NESTED = 0, F3_TREE_FLAT, F3_TREE_COMPACT };
enum {
    F3_DIRECT_MODE = 6, F3_RNS_MODE, F3_RNS_RADIX4_MODE, F3_RNS_MONTGOMERY_CRT_MODE,
    F3_RNS_SHORT_MONTGOMERY_CRT_MODE, F3_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE,
    F3_RNS_SHORT_ROOT_PROJECTION_MODE,
};

unsigned f3_abi(void);
const char *f3_gmp_version(void);
const char *f3_build_id(void);
int f3_valid_options(const f3_options *options);
int f3_matches_options(const f3_context *context, const f3_options *options);
f3_context *f3_create(const unsigned char *n, size_t nbytes,
                      const f3_options *options, f3_poll poll, void *opaque);
void f3_destroy(f3_context *context);
/* Optional immutable twiddles for independent polynomial contexts. Bind
 * while idle before allocating RNS scratch. Destroy after the borrowers.
 * Observe shared capacity only while all borrowers are idle. */
f3_rns_tables *f3_rns_tables_create(void);
int f3_bind_rns_tables(f3_context *context, f3_rns_tables *tables);
uint64_t f3_rns_tables_bytes(const f3_rns_tables *tables);
void f3_rns_tables_destroy(f3_rns_tables *tables);
int f3_polynomial(f3_context *context, unsigned operation,
                  const unsigned char *a, size_t acount,
                  const unsigned char *b, size_t bcount,
                  size_t start, size_t stop);
size_t f3_output_count(const f3_context *context);
size_t f3_output_bytes(const f3_context *context);
int f3_output(f3_context *context, unsigned char *out, size_t bytes);
uint64_t f3_counter(const f3_context *context, unsigned index);
int f3_fail_allocation(f3_context *context, uint64_t after);
int f3_poll_mode(f3_context *context, unsigned coalesce);
/* Execution choices are separate from the 17 numerical options. Zero keeps
 * the original GMP codecs/tree leaves. Direct and RNS modes use direct packed
 * limbs when capability bit 2 is present. Both RNS modes use eligible cyclic products. */
unsigned f3_simd_capabilities(void);
int f3_execution(f3_context *context, unsigned mode);
int f3_codec_bytes(unsigned mode, unsigned reverse, unsigned char *out,
                    const unsigned char *in, size_t bytes);
int f3_polynomial_repeat(f3_context *context, unsigned operation,
                  const unsigned char *a, size_t acount,
                  const unsigned char *b, size_t bcount,
                  size_t start, size_t stop, unsigned repeats);
/* Observation is separate from numerical options. Exclusive phase clocks
 * and retained allocation inventory are diagnostic, never resource quotas.
 * The context's retained bytes exclude borrowed RNS tables. */
int f3_observe(f3_context *context, unsigned enabled);
uint64_t f3_phase_counter(const f3_context *context, unsigned phase, unsigned cpu);
uint64_t f3_retained_bytes(const f3_context *context);
uint64_t f3_heap_counter(const f3_context *context, unsigned category);

/* Stage-one transport never calls curve setup or stage one. The original
 * canonical Q and a24 remain owned for replay and denominator recovery. */
int f3_begin(f3_context *context, const unsigned char *x,
             const unsigned char *z, const unsigned char *a24,
             uint32_t b1, uint32_t b2, uint32_t wheel, uint32_t block);
/* Degrees one and three match the linear and Dickson continuations. */
int f3_begin_extended(f3_context *context, const unsigned char *x,
                     const unsigned char *z, const unsigned char *a24,
                     uint32_t b1, uint32_t b2, uint32_t wheel, uint32_t block,
                     unsigned degree);
/* Positive squared indices with secondary stride 13. The wheel must be
 * divisible by 210 and coprime to 13. */
int f3_begin_square13(f3_context *context, const unsigned char *x,
                     const unsigned char *z, const unsigned char *a24,
                     uint32_t b1, uint32_t b2, uint32_t wheel, uint32_t block);
/* Canonical fixed-width X, Z, alpha and beta on y² = x(x² + alpha*x + beta).
 * Uses the degree-three continuation and its geometry rules. */
int f3_begin_translated_cubic(f3_context *context, const unsigned char *x,
                              const unsigned char *z, const unsigned char *alpha,
                              const unsigned char *beta, uint32_t b1, uint32_t b2,
                              uint32_t wheel, uint32_t block);
int f3_advance(f3_context *context, unsigned blocks, unsigned finish);
int f3_state(f3_context *context, uint32_t *next_giant, unsigned *ready);
int f3_factor(f3_context *context, unsigned char *out, size_t bytes);
int f3_event(const f3_context *context, unsigned *event, uint64_t *a, uint64_t *b);

#endif
