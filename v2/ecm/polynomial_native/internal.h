#ifndef FACTOR_POLYNOMIAL_INTERNAL_H
#define FACTOR_POLYNOMIAL_INTERNAL_H

#include "polynomial.h"
#include <gmp.h>
#include <stdatomic.h>

typedef struct {
    mpz_t *v;
    size_t length, capacity;
} polynomial_poly;

typedef struct {
    polynomial_poly **slots;
    size_t used, count, capacity;
} polynomial_arena;

typedef struct polynomial_cache polynomial_cache;
typedef struct polynomial_tree polynomial_tree;
typedef struct { unsigned char *data; size_t capacity; } polynomial_buffer;
typedef struct {
    unsigned phase;
    uint64_t wall, cpu, children_wall, children_cpu;
} polynomial_frame;

enum {
    P_CONTROL, P_ARITHMETIC, P_PACKING, P_TREES, P_POINTS,
    P_NORMALIZATION, P_FINALIZATION, P_GMP_PRODUCT, P_POLL, P_TRANSPORT,
    P_COUNT
};

enum {
    C_WORK, C_PACK_BYTES, C_UNPACK_BYTES, C_PACKED_MUL, C_SCHOOLBOOK,
    C_WINDOWS, C_CLIPPED, C_MIDDLE, C_INVERSE, C_REMAINDER,
    C_TREE, C_SCALED, C_NORMALIZE, C_POINT, C_GCD, C_RECOVERY,
    C_BLOCKS, C_POLL, C_CACHE_HIT, C_CACHE_EVICT, C_CACHE_BYTES,
    C_MAX_ATOMIC_NS, C_COPY, C_ALLOC, C_DECODE,
    C_CODEC_C_BYTES, C_CODEC_NEON_BLOCKS, C_CODEC_TAIL,
    C_ROOT_C_PAIRS, C_ROOT_NEON_PAIRS, C_ROOT_TAILS, C_SIMD_FALLBACK,
    C_CODEC_LE_NEON_BLOCKS, C_CODEC_BE_NEON_BLOCKS,
    C_RNS_PRODUCTS, C_RNS_BUTTERFLIES,
    C_COUNT
};

/* Truncated products, transposed evaluation and normalization share
 * owner-local scratch. The published H and giant cursor advance only
 * at a completed block boundary. */
struct polynomial_context {
    mpz_t n, factor, coefficient_square;
#if GMP_NUMB_BITS == 64
    size_t packed_reciprocal_limbs;
    mp_limb_t packed_reciprocal[6];
#endif
    size_t width;
    polynomial_options options;
    polynomial_poll poll;
    void *opaque;
    int error;
    _Atomic int busy;
    uint64_t counts[C_COUNT], allocation_failure;
    uint64_t last_poll_ns;
    unsigned coalesce, poll_actions, execution;
    unsigned observed, trace_depth;
    polynomial_frame trace_stack[128];
    uint64_t phase_wall[P_COUNT], phase_cpu[P_COUNT];
    polynomial_arena scratch;
    polynomial_buffer buffers[24];
    size_t buffers_used;
    polynomial_poly output, roots, h, inverse;
    polynomial_poly point, curve_coefficients, giant_cursor;
    polynomial_cache *cache;
    struct polynomial_rns *rns;
    polynomial_rns_tables *rns_tables;
    polynomial_tree *tree, *working_tree;
    uint32_t b1, b2, wheel, block, first, last, next;
    unsigned begun, ready, terminal, extension;
    unsigned event;
    uint64_t event_a, event_b;
    unsigned *babies;
    unsigned baby_wheel;
    size_t degree, baby_capacity, baby_degree;
};

void *polynomial_allocate(polynomial_context *c, size_t count, size_t size);
unsigned char *polynomial_bytes(polynomial_context *, size_t);
int polynomial_resize(polynomial_context *c, polynomial_poly *p, size_t length);
void polynomial_clear(polynomial_poly *p);
polynomial_poly *polynomial_temp(polynomial_context *c, size_t length);
int polynomial_check(polynomial_context *c);
int polynomial_copy(polynomial_context *c, polynomial_poly *out, const polynomial_poly *input);
int polynomial_slice(polynomial_context *c, polynomial_poly *out, const polynomial_poly *input,
             size_t start, size_t length, int reverse);
void polynomial_trim(polynomial_poly *p);
int polynomial_import(polynomial_context *c, polynomial_poly *out,
              const unsigned char *data, size_t count);
int polynomial_codec_enabled(const polynomial_context *);
int polynomial_direct_slots(const polynomial_context *);
int polynomial_roots_enabled(const polynomial_context *);
int polynomial_load_bytes(polynomial_context *, mpz_t, const unsigned char *, size_t, unsigned);
int polynomial_store_bytes(polynomial_context *, unsigned char *, const mpz_t, size_t, unsigned);
int polynomial_negate_roots(polynomial_context *, polynomial_poly *, const polynomial_poly *);

int polynomial_multiply(polynomial_context *, polynomial_poly *, const polynomial_poly *, const polynomial_poly *);
int polynomial_window(polynomial_context *, polynomial_poly *, const polynomial_poly *, const polynomial_poly *,
               size_t, size_t);
int polynomial_monic(polynomial_context *, polynomial_poly *, const polynomial_poly *, const polynomial_poly *);
int polynomial_inverse(polynomial_context *, polynomial_poly *, const polynomial_poly *, size_t);
int polynomial_remainder(polynomial_context *, polynomial_poly *, const polynomial_poly *, const polynomial_poly *,
                  const polynomial_poly *);
int polynomial_packed(polynomial_context *, polynomial_poly *, const polynomial_poly *, const polynomial_poly *,
               size_t, size_t);
int polynomial_evaluate(polynomial_context *, polynomial_poly *, const polynomial_poly *, const polynomial_poly *);
int polynomial_build_tree(polynomial_context *, polynomial_tree **, const polynomial_poly *, int);
const polynomial_poly *polynomial_tree_root(polynomial_tree *);
int polynomial_tree_evaluate(polynomial_context *, polynomial_poly *, const polynomial_poly *, polynomial_tree *, const polynomial_poly *);
int polynomial_scalar(polynomial_context *, polynomial_poly *, uint64_t);
int polynomial_point_add(polynomial_context *, polynomial_poly *, const polynomial_poly *, const polynomial_poly *, const polynomial_poly *);
int polynomial_normalize(polynomial_context *, polynomial_poly *, const polynomial_poly *, const unsigned char *, const uint64_t *, unsigned);
int polynomial_cubic_roots(polynomial_context *, polynomial_poly *, uint32_t, uint32_t);
int polynomial_found(polynomial_context *, const mpz_t, unsigned, uint64_t, uint64_t);
void polynomial_clear_tree(polynomial_tree *);
void polynomial_clear_cache(polynomial_context *);
void polynomial_rns_release(polynomial_context *);
uint64_t polynomial_rns_bytes(const polynomial_context *);
size_t polynomial_rns_period(const polynomial_context *, const polynomial_poly *, const polynomial_poly *,
                    size_t, size_t, size_t);
size_t polynomial_rns_monic_period(const polynomial_context *, const polynomial_poly *, const polynomial_poly *,
                           size_t length);
int polynomial_rns_monic(polynomial_context *, polynomial_poly *, const polynomial_poly *, const polynomial_poly *,
                  size_t period);
int polynomial_rns_window(polynomial_context *, polynomial_poly *, const polynomial_poly *, const polynomial_poly *,
                  size_t, size_t, size_t);
uint64_t polynomial_tree_bytes(const polynomial_tree *);
uint64_t polynomial_cache_bytes(const polynomial_context *);
uint64_t polynomial_poly_bytes(const polynomial_poly *);
uint64_t polynomial_now(polynomial_context *, int);
unsigned polynomial_trace_enter(polynomial_context *, unsigned);
void polynomial_trace_leave(polynomial_context *, unsigned);

enum { POLYNOMIAL_SQUARE_13 = 2, POLYNOMIAL_SQUARE_STRIDE = 13 };

/* Choose the representative congruent to 1 modulo 6 from the two signs
 * of an odd, coprime wheel offset. The caller supplies a wheel divisible
 * by 210. */
static inline uint32_t polynomial_square_baby(uint32_t wheel, uint32_t offset)
{
    return (offset % 6 == 1 ? offset : wheel - offset) * POLYNOMIAL_SQUARE_STRIDE;
}

#endif
