#ifndef FACTOR_POLYNOMIAL_NATIVE_H
#define FACTOR_POLYNOMIAL_NATIVE_H

#include <stddef.h>
#include <stdint.h>

/* Public transport uses fixed-width unsigned big-endian residues. Packing
 * inside GMP uses explicitly separate little-endian coefficient slots. */
typedef struct polynomial_context polynomial_context;
typedef struct polynomial_rns_tables polynomial_rns_tables;
typedef int (*polynomial_poll)(void *opaque);

typedef struct polynomial_options {
    unsigned evaluation, products, packing, tree_layout;
    unsigned monic_products, decode_window, giant_reuse;
    unsigned selective_normalization, tight_inverse, target_inverse;
    unsigned crop_windows, prune_clipped, monic_windows, small_kernels;
    unsigned evaluation_block_size, middle_cutoff;
    uint64_t packed_cache_bytes;
} polynomial_options;

enum {
    POLYNOMIAL_OK = 0, POLYNOMIAL_FACTOR = 1, POLYNOMIAL_COMPLETE = 2, POLYNOMIAL_SATURATED = 3,
    POLYNOMIAL_INVALID = -1, POLYNOMIAL_ALLOC = -2, POLYNOMIAL_CANCELLED = -3,
    POLYNOMIAL_BUSY = -4, POLYNOMIAL_BUILD = -5
};

enum {
    POLYNOMIAL_MUL = 0, POLYNOMIAL_WINDOW = 1, POLYNOMIAL_MONIC = 2, POLYNOMIAL_INVERSE = 3,
    POLYNOMIAL_REMAINDER = 4, POLYNOMIAL_EVALUATE = 5, POLYNOMIAL_NEGATE = 6
};

enum { POLYNOMIAL_TREE_NESTED = 0, POLYNOMIAL_TREE_FLAT, POLYNOMIAL_TREE_COMPACT };
enum {
    POLYNOMIAL_DIRECT_MODE = 6, POLYNOMIAL_RNS_MODE, POLYNOMIAL_RNS_RADIX4_MODE, POLYNOMIAL_RNS_MONTGOMERY_CRT_MODE,
    POLYNOMIAL_RNS_SHORT_MONTGOMERY_CRT_MODE, POLYNOMIAL_RNS_LATE_SHORT_MONTGOMERY_CRT_MODE,
    POLYNOMIAL_RNS_SHORT_ROOT_PROJECTION_MODE,
};

unsigned polynomial_abi(void);
const char *polynomial_gmp_version(void);
const char *polynomial_build_id(void);
int polynomial_valid_options(const polynomial_options *options);
int polynomial_matches_options(const polynomial_context *context, const polynomial_options *options);
polynomial_context *polynomial_create(const unsigned char *n, size_t nbytes,
                      const polynomial_options *options, polynomial_poll poll, void *opaque);
void polynomial_destroy(polynomial_context *context);
/* Optional immutable twiddles for independent polynomial contexts. Bind
 * while idle before allocating RNS scratch. Destroy after the borrowers.
 * Observe shared capacity only while all borrowers are idle. */
polynomial_rns_tables *polynomial_rns_tables_create(void);
int polynomial_bind_rns_tables(polynomial_context *context, polynomial_rns_tables *tables);
uint64_t polynomial_rns_tables_bytes(const polynomial_rns_tables *tables);
void polynomial_rns_tables_destroy(polynomial_rns_tables *tables);
int polynomial_execute(polynomial_context *context, unsigned operation,
                  const unsigned char *a, size_t acount,
                  const unsigned char *b, size_t bcount,
                  size_t start, size_t stop);
size_t polynomial_output_count(const polynomial_context *context);
size_t polynomial_output_bytes(const polynomial_context *context);
int polynomial_output(polynomial_context *context, unsigned char *out, size_t bytes);
uint64_t polynomial_counter(const polynomial_context *context, unsigned index);
int polynomial_fail_allocation(polynomial_context *context, uint64_t after);
int polynomial_poll_mode(polynomial_context *context, unsigned coalesce);
/* Execution choices are separate from the 17 numerical options. Zero keeps
 * the original GMP codecs/tree leaves. Direct and RNS modes use direct packed
 * limbs when capability bit 2 is present. Both RNS modes use eligible cyclic products. */
unsigned polynomial_simd_capabilities(void);
int polynomial_execution(polynomial_context *context, unsigned mode);
int polynomial_codec_bytes(unsigned mode, unsigned reverse, unsigned char *out,
                    const unsigned char *in, size_t bytes);
int polynomial_execute_repeat(polynomial_context *context, unsigned operation,
                  const unsigned char *a, size_t acount,
                  const unsigned char *b, size_t bcount,
                  size_t start, size_t stop, unsigned repeats);
/* Observation is separate from numerical options. Exclusive phase clocks
 * and retained allocation inventory are diagnostic, never resource quotas.
 * The context's retained bytes exclude borrowed RNS tables. */
int polynomial_observe(polynomial_context *context, unsigned enabled);
uint64_t polynomial_phase_counter(const polynomial_context *context, unsigned phase, unsigned cpu);
uint64_t polynomial_retained_bytes(const polynomial_context *context);
uint64_t polynomial_heap_counter(const polynomial_context *context, unsigned category);

/* Stage-one transport never calls curve setup or stage one. The original
 * canonical Q and a24 remain owned for replay and denominator recovery. */
int polynomial_begin(polynomial_context *context, const unsigned char *x,
             const unsigned char *z, const unsigned char *a24,
             uint32_t b1, uint32_t b2, uint32_t wheel, uint32_t block);
/* Degrees one and three match the linear and Dickson continuations. */
int polynomial_begin_extended(polynomial_context *context, const unsigned char *x,
                     const unsigned char *z, const unsigned char *a24,
                     uint32_t b1, uint32_t b2, uint32_t wheel, uint32_t block,
                     unsigned degree);
/* Positive squared indices with secondary stride 13. The wheel must be
 * divisible by 210 and coprime to 13. */
int polynomial_begin_square13(polynomial_context *context, const unsigned char *x,
                     const unsigned char *z, const unsigned char *a24,
                     uint32_t b1, uint32_t b2, uint32_t wheel, uint32_t block);
/* Canonical fixed-width X, Z, alpha and beta on y² = x(x² + alpha*x + beta).
 * Uses the degree-three continuation and its geometry rules. */
int polynomial_begin_translated_cubic(polynomial_context *context, const unsigned char *x,
                              const unsigned char *z, const unsigned char *alpha,
                              const unsigned char *beta, uint32_t b1, uint32_t b2,
                              uint32_t wheel, uint32_t block);
int polynomial_advance(polynomial_context *context, unsigned blocks, unsigned finish);
int polynomial_state(polynomial_context *context, uint32_t *next_giant, unsigned *ready);
int polynomial_factor(polynomial_context *context, unsigned char *out, size_t bytes);
int polynomial_event(const polynomial_context *context, unsigned *event, uint64_t *a, uint64_t *b);

#endif
