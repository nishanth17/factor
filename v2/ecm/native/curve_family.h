/* Additive, feature-specific full-point ABI. Uses packet.h's canonical types. */
#ifndef FACTOR_ECM_CURVE_FAMILY_H
#define FACTOR_ECM_CURVE_FAMILY_H
typedef struct ecm_curve_family_program ecm_curve_family_program;
typedef struct ecm_curve_family_context ecm_curve_family_context;
typedef struct ecm_curve_family_schedule ecm_curve_family_schedule;
/* Status 2 publishes a full point; 8 publishes checked Edwards XZ only.
 * Status 3 exposes a proper factor, 4 requires the caller's exact replay.
 */
typedef struct {
    unsigned status, model, output_extended;
    size_t position, instructions;
    unsigned long long calls, work, doubles, triples, additions;
} ecm_curve_family_info;

unsigned ecm_curve_family_abi(void);
unsigned ecm_curve_family_sequence_abi(void);
int ecm_curve_family_sequence_begin(ecm_curve_family_context *context, ecm_curve_family_program *const *programs,
                            size_t count, ecm_value n, ecm_value a, ecm_value d,
                            const ecm_value *point, const ecm_value *mapped,
                            unsigned flags);
unsigned long long ecm_curve_family_sequence_stat(const ecm_curve_family_context *context,
                                          unsigned field);
int ecm_curve_family_sequence_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out);
typedef struct ecm_curve_family_pair_program ecm_curve_family_pair_program;
unsigned ecm_curve_family_pairs_abi(void);
int ecm_curve_family_pair_program_create(ecm_curve_family_pair_program **out,
                                 unsigned long long b1, unsigned long long b2,
                                 unsigned long long lo, unsigned long long hi,
                                 unsigned long long distance,
                                 unsigned long long wheel,
                                 const unsigned char *primes, size_t prime_size,
                                 const unsigned char *code, size_t code_size);
int ecm_curve_family_pair_program_destroy(ecm_curve_family_pair_program *program);
int ecm_curve_family_pairs_begin(ecm_curve_family_context *context, const ecm_value *fields,
                          unsigned long long b1, unsigned long long b2,
                          unsigned distance, unsigned wheel, unsigned batch);
int ecm_curve_family_pairs_feed(ecm_curve_family_context *context, ecm_curve_family_pair_program *program);
unsigned long long ecm_curve_family_pairs_stat(const ecm_curve_family_context *context, unsigned field);
int ecm_curve_family_pairs_get(const ecm_curve_family_context *context, unsigned field, size_t index,
                       ecm_atom *out);
int ecm_curve_family_program_create(ecm_curve_family_program **out, ecm_value scalar,
                          const unsigned char *code, size_t size,
                          unsigned slots, unsigned output, unsigned model,
                          unsigned native_tripling, size_t normalize_at,
                          const unsigned short *normalize, size_t count);
int ecm_curve_family_program_destroy(ecm_curve_family_program *program);
ecm_curve_family_context *ecm_curve_family_create(ecm_context *arithmetic);
void ecm_curve_family_destroy(ecm_curve_family_context *context);
int ecm_curve_family_begin(ecm_curve_family_context *context, ecm_curve_family_program *program,
                 ecm_value n, ecm_value a, ecm_value d,
                 const ecm_value *point, unsigned flags);
int ecm_curve_family_step(ecm_curve_family_context *context, unsigned milliseconds,
                unsigned actions);
int ecm_curve_family_info_get(const ecm_curve_family_context *context, ecm_curve_family_info *info);
int ecm_curve_family_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out);
void ecm_curve_family_cancel(ecm_curve_family_context *context);
void ecm_curve_family_abort(ecm_curve_family_context *context);
int ecm_curve_family_faults(ecm_curve_family_context *context, unsigned cancel_after_actions);
unsigned ecm_curve_family_scheduled_abi(void);
int ecm_curve_family_schedule_create(ecm_curve_family_schedule **out, ecm_value scalar,
                            const unsigned char *code, size_t size,
                            unsigned maximum, unsigned mixed, unsigned sparse,
                            unsigned long long actions);
int ecm_curve_family_schedule_destroy(ecm_curve_family_schedule *program);
int ecm_curve_family_scheduled_begin(ecm_curve_family_context *context, ecm_curve_family_schedule *program,
                           ecm_value n, ecm_value d, const ecm_value *point,
                           unsigned flags);
int ecm_curve_family_scheduled_get(const ecm_curve_family_context *context, unsigned field,
                         ecm_atom *out);
unsigned ecm_curve_family_auxiliary_abi(void);
int ecm_curve_family_aux_configure(ecm_curve_family_context *context, ecm_value n, unsigned family,
                         unsigned long long offset, unsigned long long step,
                         unsigned flags);
int ecm_curve_family_aux_begin(ecm_curve_family_context *context, unsigned long long index,
                     unsigned long long parameter);
int ecm_curve_family_aux_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out);
unsigned long long ecm_curve_family_aux_stat(const ecm_curve_family_context *context, unsigned field);
unsigned ecm_curve_family_construction_abi(void);
int ecm_curve_family_setup_begin(ecm_curve_family_context *context, unsigned long long index,
                       unsigned long long parameter, unsigned fused);
int ecm_curve_family_setup_map(ecm_curve_family_context *context);
int ecm_curve_family_setup_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out);
unsigned long long ecm_curve_family_setup_stat(const ecm_curve_family_context *context, unsigned field);
int ecm_curve_family_setup_faults(ecm_curve_family_context *context, unsigned cancel_phase);
typedef struct ecm_curve_family_differential_program ecm_curve_family_differential_program;
unsigned ecm_curve_family_differential_abi(void);
unsigned ecm_curve_family_ladder_replay_abi(void);
unsigned ecm_curve_family_prepared_abi(void);
int ecm_curve_family_prepared_begin(ecm_context *c, const ecm_value *fields,
                           unsigned long long b1, unsigned long long b2,
                           unsigned chunk, unsigned batch, unsigned segment,
                           unsigned long long *incurred);
int ecm_curve_family_differential_program_create(ecm_curve_family_differential_program **out,
                                        const ecm_curve_unit *units, size_t count);
int ecm_curve_family_differential_program_destroy(ecm_curve_family_differential_program *program);
int ecm_curve_family_differential_begin(ecm_curve_family_context *context,
                               ecm_curve_family_differential_program *program, ecm_value n,
                               ecm_value x, ecm_value z, ecm_value alpha,
                               ecm_value beta, unsigned cubic, unsigned pooled);
int ecm_curve_family_differential_get(const ecm_curve_family_context *context, unsigned field,
                             ecm_atom *out);
unsigned ecm_curve_family_differential_replayed(const ecm_curve_family_context *context);
unsigned ecm_curve_family_kummer_abi(void);
int ecm_curve_family_kummer_begin(ecm_curve_family_context *context, ecm_curve_family_schedule *program,
                          ecm_value n, ecm_value coefficient, ecm_value x,
                          ecm_value z, ecm_value root, unsigned flags);
int ecm_curve_family_cd_setup_begin(ecm_curve_family_context *context, ecm_value n,
                           unsigned long long parameter, unsigned inverse_first);
int ecm_curve_family_quotient_map_begin(ecm_curve_family_context *context, ecm_value n, ecm_value d,
                               const ecm_value *point, unsigned inverse_first);
int ecm_curve_family_kummer_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out);
unsigned ecm_curve_family_kummer_reason(const ecm_curve_family_context *context);
unsigned ecm_curve_family_models_abi(void);
int ecm_curve_family_models_setup_begin(ecm_curve_family_context *context, ecm_value n,
                               const ecm_value *row, unsigned negatives,
                               unsigned hessian);
int ecm_curve_family_models_montgomery_begin(ecm_curve_family_context *context, ecm_value n,
                                    ecm_value a, ecm_value d,
                                    const ecm_value *point);
int ecm_curve_family_models_cubic_begin(ecm_curve_family_context *context, ecm_value n,
                               ecm_value tn, ecm_value td, ecm_value a,
                               const ecm_value *point);
int ecm_curve_family_models_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out);
unsigned ecm_curve_family_models_reason(const ecm_curve_family_context *context);
unsigned ecm_curve_family_recovery_abi(void);
unsigned ecm_curve_family_checks_abi(void);
int ecm_curve_family_checks_run(ecm_curve_family_context *context, const ecm_value *fields,
                        unsigned operation, unsigned long long *incurred);
int ecm_curve_family_checks_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out);
int ecm_curve_family_recovery_begin(ecm_curve_family_context *context, ecm_value n,
                            ecm_value tn, ecm_value td, ecm_value d,
                            const ecm_value *point, unsigned long long scalar,
                            unsigned long long catalogue_a);
int ecm_curve_family_recovery_get(const ecm_curve_family_context *context, unsigned field, ecm_atom *out);
unsigned ecm_curve_family_recovery_reason(const ecm_curve_family_context *context);
unsigned ecm_curve_family_continuation_abi(void);
int ecm_curve_family_continuation_begin(ecm_context *context, const ecm_value *fields,
                                unsigned cubic, unsigned long long b1,
                                unsigned long long b2, unsigned chunk,
                                unsigned batch, unsigned segment,
                                unsigned long long *incurred);
#endif
