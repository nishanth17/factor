/* Additive, feature-specific full-point ABI. Uses packet.h's canonical types. */
#ifndef FACTOR_ECM_F2_H
#define FACTOR_ECM_F2_H
typedef struct b4_f2_program b4_f2_program;
typedef struct b4_f2_context b4_f2_context;
typedef struct b4_f2_schedule b4_f2_schedule;
/* Status 2 publishes a full point; 8 publishes checked Edwards XZ only.
 * Status 3 exposes a proper factor, 4 requires the caller's exact replay.
 */
typedef struct {
    unsigned status, model, output_extended;
    size_t position, instructions;
    unsigned long long calls, work, doubles, triples, additions;
} b4_f2_info;

unsigned b4_f2_abi(void);
unsigned b4_f2_sequence_abi(void);
int b4_f2_sequence_begin(b4_f2_context *context, b4_f2_program *const *programs,
                            size_t count, b4_value n, b4_value a, b4_value d,
                            const b4_value *point, const b4_value *mapped,
                            unsigned flags);
unsigned long long b4_f2_sequence_stat(const b4_f2_context *context,
                                          unsigned field);
int b4_f2_sequence_get(const b4_f2_context *context, unsigned field, b4_atom *out);
typedef struct b4_f2_pair_program b4_f2_pair_program;
unsigned b4_f2_pairs_abi(void);
int b4_f2_pair_program_create(b4_f2_pair_program **out,
                                 unsigned long long b1, unsigned long long b2,
                                 unsigned long long lo, unsigned long long hi,
                                 unsigned long long distance,
                                 unsigned long long wheel,
                                 const unsigned char *primes, size_t prime_size,
                                 const unsigned char *code, size_t code_size);
int b4_f2_pair_program_destroy(b4_f2_pair_program *program);
int b4_f2_pairs_begin(b4_f2_context *context, const b4_value *fields,
                          unsigned long long b1, unsigned long long b2,
                          unsigned distance, unsigned wheel, unsigned batch);
int b4_f2_pairs_feed(b4_f2_context *context, b4_f2_pair_program *program);
unsigned long long b4_f2_pairs_stat(const b4_f2_context *context, unsigned field);
int b4_f2_pairs_get(const b4_f2_context *context, unsigned field, size_t index,
                       b4_atom *out);
int b4_f2_program_create(b4_f2_program **out, b4_value scalar,
                          const unsigned char *code, size_t size,
                          unsigned slots, unsigned output, unsigned model,
                          unsigned native_tripling, size_t normalize_at,
                          const unsigned short *normalize, size_t count);
int b4_f2_program_destroy(b4_f2_program *program);
b4_f2_context *b4_f2_create(b4_context *arithmetic);
void b4_f2_destroy(b4_f2_context *context);
int b4_f2_begin(b4_f2_context *context, b4_f2_program *program,
                 b4_value n, b4_value a, b4_value d,
                 const b4_value *point, unsigned flags);
int b4_f2_step(b4_f2_context *context, unsigned milliseconds,
                unsigned actions);
int b4_f2_info_get(const b4_f2_context *context, b4_f2_info *info);
int b4_f2_get(const b4_f2_context *context, unsigned field, b4_atom *out);
void b4_f2_cancel(b4_f2_context *context);
void b4_f2_abort(b4_f2_context *context);
int b4_f2_faults(b4_f2_context *context, unsigned cancel_after_actions);
unsigned b4_f2_scheduled_abi(void);
int b4_f2_schedule_create(b4_f2_schedule **out, b4_value scalar,
                            const unsigned char *code, size_t size,
                            unsigned maximum, unsigned mixed, unsigned sparse,
                            unsigned long long actions);
int b4_f2_schedule_destroy(b4_f2_schedule *program);
int b4_f2_scheduled_begin(b4_f2_context *context, b4_f2_schedule *program,
                           b4_value n, b4_value d, const b4_value *point,
                           unsigned flags);
int b4_f2_scheduled_get(const b4_f2_context *context, unsigned field,
                         b4_atom *out);
unsigned b4_f2_auxiliary_abi(void);
int b4_f2_aux_configure(b4_f2_context *context, b4_value n, unsigned family,
                         unsigned long long offset, unsigned long long step,
                         unsigned flags);
int b4_f2_aux_begin(b4_f2_context *context, unsigned long long index,
                     unsigned long long parameter);
int b4_f2_aux_get(const b4_f2_context *context, unsigned field, b4_atom *out);
unsigned long long b4_f2_aux_stat(const b4_f2_context *context, unsigned field);
unsigned b4_f2_construction_abi(void);
int b4_f2_setup_begin(b4_f2_context *context, unsigned long long index,
                       unsigned long long parameter, unsigned fused);
int b4_f2_setup_map(b4_f2_context *context);
int b4_f2_setup_get(const b4_f2_context *context, unsigned field, b4_atom *out);
unsigned long long b4_f2_setup_stat(const b4_f2_context *context, unsigned field);
int b4_f2_setup_faults(b4_f2_context *context, unsigned cancel_phase);
typedef struct b4_f2_differential_program b4_f2_differential_program;
unsigned b4_f2_differential_abi(void);
unsigned b4_f2_ladder_replay_abi(void);
unsigned b4_f2_prepared_abi(void);
int b4_f2_prepared_begin(b4_context *c, const b4_value *fields,
                           unsigned long long b1, unsigned long long b2,
                           unsigned chunk, unsigned batch, unsigned segment,
                           unsigned long long *incurred);
int b4_f2_differential_program_create(b4_f2_differential_program **out,
                                        const b4_curve_unit *units, size_t count);
int b4_f2_differential_program_destroy(b4_f2_differential_program *program);
int b4_f2_differential_begin(b4_f2_context *context,
                               b4_f2_differential_program *program, b4_value n,
                               b4_value x, b4_value z, b4_value alpha,
                               b4_value beta, unsigned cubic, unsigned pooled);
int b4_f2_differential_get(const b4_f2_context *context, unsigned field,
                             b4_atom *out);
unsigned b4_f2_differential_replayed(const b4_f2_context *context);
unsigned b4_f2_kummer_abi(void);
int b4_f2_kummer_begin(b4_f2_context *context, b4_f2_schedule *program,
                          b4_value n, b4_value coefficient, b4_value x,
                          b4_value z, b4_value root, unsigned flags);
int b4_f2_cd_setup_begin(b4_f2_context *context, b4_value n,
                           unsigned long long parameter, unsigned inverse_first);
int b4_f2_quotient_map_begin(b4_f2_context *context, b4_value n, b4_value d,
                               const b4_value *point, unsigned inverse_first);
int b4_f2_kummer_get(const b4_f2_context *context, unsigned field, b4_atom *out);
unsigned b4_f2_kummer_reason(const b4_f2_context *context);
unsigned b4_f2_models_abi(void);
int b4_f2_models_setup_begin(b4_f2_context *context, b4_value n,
                               const b4_value *row, unsigned negatives,
                               unsigned hessian);
int b4_f2_models_montgomery_begin(b4_f2_context *context, b4_value n,
                                    b4_value a, b4_value d,
                                    const b4_value *point);
int b4_f2_models_cubic_begin(b4_f2_context *context, b4_value n,
                               b4_value tn, b4_value td, b4_value a,
                               const b4_value *point);
int b4_f2_models_get(const b4_f2_context *context, unsigned field, b4_atom *out);
unsigned b4_f2_models_reason(const b4_f2_context *context);
unsigned b4_f2_recovery_abi(void);
unsigned b4_f2_checks_abi(void);
int b4_f2_checks_run(b4_f2_context *context, const b4_value *fields,
                        unsigned operation, unsigned long long *incurred);
int b4_f2_checks_get(const b4_f2_context *context, unsigned field, b4_atom *out);
int b4_f2_recovery_begin(b4_f2_context *context, b4_value n,
                            b4_value tn, b4_value td, b4_value d,
                            const b4_value *point, unsigned long long scalar,
                            unsigned long long catalogue_a);
int b4_f2_recovery_get(const b4_f2_context *context, unsigned field, b4_atom *out);
unsigned b4_f2_recovery_reason(const b4_f2_context *context);
unsigned b4_f2_continuation_abi(void);
int b4_f2_continuation_begin(b4_context *context, const b4_value *fields,
                                unsigned cubic, unsigned long long b1,
                                unsigned long long b2, unsigned chunk,
                                unsigned batch, unsigned segment,
                                unsigned long long *incurred);
#endif
