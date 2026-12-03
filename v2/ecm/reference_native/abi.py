"""Shared declarations for the native ECM CFFI bindings."""

from hashlib import sha256

BINDING_FILE = "_factor_reference_ecm_abi.abi"
MAX_BINDING_BYTES = 128 * 1024
CDEF = """
typedef struct ref_plan ref_plan;
typedef struct ref_batch ref_batch;
typedef struct ref_team ref_team;
typedef struct ref_curve_family_source ref_curve_family_source;
typedef struct { uint64_t work, replay_actions, duplicates; }
    ref_curve_family_source_progress;
unsigned ref_curve_family_source_abi(void);
int ref_curve_family_source_begin(ref_curve_family_source **, ref_batch *,
    const ref_plan *,
                        const unsigned char *, size_t, int, uint32_t, uint32_t,
                        size_t, size_t);
int ref_curve_family_team_begin(ref_curve_family_source **, ref_team *,
    const ref_plan *,
                      const unsigned char *, size_t, int, uint32_t, uint32_t,
                      size_t, size_t);
void ref_curve_family_source_read(const ref_curve_family_source *,
    ref_curve_family_source_progress *);
void ref_curve_family_source_destroy(ref_curve_family_source *);
typedef int (*ref_poll)(void *);
typedef struct polynomial_options {
    unsigned evaluation, products, packing, tree_layout;
    unsigned monic_products, decode_window, giant_reuse;
    unsigned selective_normalization, tight_inverse, target_inverse;
    unsigned crop_windows, prune_clipped, monic_windows, small_kernels;
    unsigned evaluation_block_size, middle_cutoff;
    uint64_t packed_cache_bytes;
} polynomial_options;
int ref_plan_wide_defaults(const ref_plan *, polynomial_options *);
int ref_plan_set_wide_options(ref_plan *, const polynomial_options *);
typedef struct {
    uint64_t actions;
    uint64_t completed;
    uint64_t saturated;
    uint64_t outcome_curve;
    unsigned factor_stage;
} ref_progress;
unsigned ref_abi(void);
const char *ref_gmp_version(void);
ref_plan *ref_plan_create(uint32_t, uint32_t);
ref_plan *ref_plan_create_paired(uint32_t, uint32_t, uint32_t);
unsigned ref_wide_supported(void);
unsigned ref_wide_codecs(void);
int ref_wide_geometry(uint32_t, uint32_t, uint32_t, uint32_t);
ref_plan *ref_plan_create_wide_codec(uint32_t, uint32_t, uint32_t, uint32_t,
                                   unsigned);
ref_plan *ref_plan_create_batch_square(uint32_t, uint32_t, uint32_t, uint32_t,
                                     unsigned);
ref_plan *ref_plan_create_batch_ladder(uint32_t, uint32_t, uint32_t, uint32_t,
                                     unsigned);
ref_plan *ref_plan_create_batch_2(uint32_t, uint32_t, uint32_t, uint32_t,
                                unsigned, unsigned);
ref_plan *ref_plan_create_prac(uint32_t, uint32_t, uint32_t, uint32_t,
                             uint32_t, unsigned);
ref_plan *ref_plan_create_dickson3(uint32_t, uint32_t, uint32_t, uint32_t,
                                  unsigned, unsigned);
ref_plan *ref_plan_create_square13(uint32_t, uint32_t, uint32_t, uint32_t,
                                  unsigned, unsigned);
void ref_plan_destroy(ref_plan *);
ref_batch *ref_batch_create(void);
void ref_batch_destroy(ref_batch *);
void ref_batch_abandon(ref_batch *);
int ref_batch_set_poll(ref_batch *, ref_poll, void *);
uint64_t ref_batch_wide_work(const ref_batch *);
int ref_batch_begin_bytes(ref_batch *, const ref_plan *, const unsigned char *,
                          size_t, const uint64_t *, size_t);
int ref_batch_step(ref_batch *, unsigned, unsigned, ref_progress *);
size_t ref_batch_factor_bytes(const ref_batch *, unsigned char *);
ref_team *ref_team_create(unsigned);
void ref_team_destroy(ref_team *);
void ref_team_abandon(ref_team *);
int ref_team_set_poll(ref_team *, ref_poll, void *);
uint64_t ref_team_wide_work(const ref_team *);
uint64_t ref_team_rns_table_bytes(const ref_team *);
uint64_t ref_team_discarded_wide_work(const ref_team *);
int ref_team_begin_bytes(ref_team *, const ref_plan *, const unsigned char *,
                         size_t, const uint64_t *, size_t);
int ref_team_begin_charts_bytes(ref_team *, const ref_plan *,
    const unsigned char *, size_t, const unsigned char *, size_t, size_t);
int ref_team_step(ref_team *, unsigned, unsigned, ref_progress *);
size_t ref_team_factor_bytes(const ref_team *, unsigned char *);
unsigned ref_team_peak_workers(const ref_team *);
uint64_t ref_team_discarded_actions(const ref_team *);
"""
CDEF_SHA256 = sha256(CDEF.encode()).hexdigest()

EDWARDS_CDEF = (
    CDEF
    + """
typedef struct ref_edwards_source ref_edwards_source;
unsigned ref_edwards_source_abi(void);
int ref_edwards_batch_begin(ref_edwards_source **, ref_batch *,
    const ref_plan *, const unsigned char *, size_t, const unsigned char *,
    size_t, size_t);
int ref_edwards_team_begin(ref_edwards_source **, ref_team *, const ref_plan *,
    const unsigned char *, size_t, const unsigned char *, size_t, size_t);
void ref_edwards_source_destroy(ref_edwards_source *);
"""
)
EDWARDS_CDEF_SHA256 = sha256(EDWARDS_CDEF.encode()).hexdigest()
