#ifndef FACTOR_F3_INTERNAL_H
#define FACTOR_F3_INTERNAL_H

#include "f3.h"
#include <gmp.h>
#include <stdatomic.h>

typedef struct {
    mpz_t *v;
    size_t length, capacity;
} f3_poly;

typedef struct {
    f3_poly **slots;
    size_t used, count, capacity;
} f3_arena;

typedef struct f3_cache f3_cache;
typedef struct f3_tree f3_tree;
typedef struct { unsigned char *data; size_t capacity; } f3_buffer;
typedef struct {
    unsigned phase;
    uint64_t wall, cpu, children_wall, children_cpu;
} f3_frame;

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
struct f3_context {
    mpz_t n, factor, coefficient_square;
#if GMP_NUMB_BITS == 64
    size_t packed_reciprocal_limbs;
    mp_limb_t packed_reciprocal[6];
#endif
    size_t width;
    f3_options options;
    f3_poll poll;
    void *opaque;
    int error;
    _Atomic int busy;
    uint64_t counts[C_COUNT], allocation_failure;
    uint64_t last_poll_ns;
    unsigned coalesce, poll_actions, execution;
    unsigned observed, trace_depth;
    f3_frame trace_stack[128];
    uint64_t phase_wall[P_COUNT], phase_cpu[P_COUNT];
    f3_arena scratch;
    f3_buffer buffers[24];
    size_t buffers_used;
    f3_poly output, roots, h, inverse;
    f3_poly point, curve_coefficients, giant_cursor;
    f3_cache *cache;
    struct f3_rns *rns;
    f3_rns_tables *rns_tables;
    f3_tree *tree, *working_tree;
    uint32_t b1, b2, wheel, block, first, last, next;
    unsigned begun, ready, terminal, extension;
    unsigned event;
    uint64_t event_a, event_b;
    unsigned *babies;
    unsigned baby_wheel;
    size_t degree, baby_capacity, baby_degree;
};

void *f3_allocate(f3_context *c, size_t count, size_t size);
unsigned char *f3_bytes(f3_context *, size_t);
int f3_resize(f3_context *c, f3_poly *p, size_t length);
void f3_clear(f3_poly *p);
f3_poly *f3_temp(f3_context *c, size_t length);
int f3_check(f3_context *c);
int f3_copy(f3_context *c, f3_poly *out, const f3_poly *input);
int f3_slice(f3_context *c, f3_poly *out, const f3_poly *input,
             size_t start, size_t length, int reverse);
void f3_trim(f3_poly *p);
int f3_import(f3_context *c, f3_poly *out,
              const unsigned char *data, size_t count);
int f3_codec_enabled(const f3_context *);
int f3_direct_slots(const f3_context *);
int f3_roots_enabled(const f3_context *);
int f3_load_bytes(f3_context *, mpz_t, const unsigned char *, size_t, unsigned);
int f3_store_bytes(f3_context *, unsigned char *, const mpz_t, size_t, unsigned);
int f3_negate_roots(f3_context *, f3_poly *, const f3_poly *);

int f3_multiply(f3_context *, f3_poly *, const f3_poly *, const f3_poly *);
int f3_window(f3_context *, f3_poly *, const f3_poly *, const f3_poly *,
               size_t, size_t);
int f3_monic(f3_context *, f3_poly *, const f3_poly *, const f3_poly *);
int f3_inverse(f3_context *, f3_poly *, const f3_poly *, size_t);
int f3_remainder(f3_context *, f3_poly *, const f3_poly *, const f3_poly *,
                  const f3_poly *);
int f3_packed(f3_context *, f3_poly *, const f3_poly *, const f3_poly *,
               size_t, size_t);
int f3_evaluate(f3_context *, f3_poly *, const f3_poly *, const f3_poly *);
int f3_build_tree(f3_context *, f3_tree **, const f3_poly *, int);
const f3_poly *f3_tree_root(f3_tree *);
int f3_tree_evaluate(f3_context *, f3_poly *, const f3_poly *, f3_tree *, const f3_poly *);
int f3_scalar(f3_context *, f3_poly *, uint64_t);
int f3_point_add(f3_context *, f3_poly *, const f3_poly *, const f3_poly *, const f3_poly *);
int f3_normalize(f3_context *, f3_poly *, const f3_poly *, const unsigned char *, const uint64_t *, unsigned);
int f3_cubic_roots(f3_context *, f3_poly *, uint32_t, uint32_t);
int f3_found(f3_context *, const mpz_t, unsigned, uint64_t, uint64_t);
void f3_clear_tree(f3_tree *);
void f3_clear_cache(f3_context *);
void f3_rns_release(f3_context *);
uint64_t f3_rns_bytes(const f3_context *);
size_t f3_rns_period(const f3_context *, const f3_poly *, const f3_poly *,
                    size_t, size_t, size_t);
size_t f3_rns_monic_period(const f3_context *, const f3_poly *, const f3_poly *,
                           size_t length);
int f3_rns_monic(f3_context *, f3_poly *, const f3_poly *, const f3_poly *,
                  size_t period);
int f3_rns_window(f3_context *, f3_poly *, const f3_poly *, const f3_poly *,
                  size_t, size_t, size_t);
uint64_t f3_tree_bytes(const f3_tree *);
uint64_t f3_cache_bytes(const f3_context *);
uint64_t f3_poly_bytes(const f3_poly *);
uint64_t f3_now(f3_context *, int);
unsigned f3_trace_enter(f3_context *, unsigned);
void f3_trace_leave(f3_context *, unsigned);

enum { F3_SQUARE_13 = 2, F3_SQUARE_STRIDE = 13 };

/* Choose the representative congruent to 1 modulo 6 from the two signs
 * of an odd, coprime wheel offset. The caller supplies a wheel divisible
 * by 210. */
static inline uint32_t f3_square_baby(uint32_t wheel, uint32_t offset)
{
    return (offset % 6 == 1 ? offset : wheel - offset) * F3_SQUARE_STRIDE;
}

#endif
