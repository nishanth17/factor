#ifndef FACTOR_ECM_NEON_SCREEN_H
#define FACTOR_ECM_NEON_SCREEN_H

typedef struct neon_ecm_context neon_ecm_context;
typedef struct { const unsigned char *data; unsigned size; } neon_ecm_value;
typedef struct {
    double wall, cpu;
    unsigned long long checksum, pairs;
    int qos_set, qos_get, relative_priority;
    unsigned requested_qos, observed_qos;
    unsigned long long thread_id;
    int thread_id_status;
} neon_ecm_observation;
typedef struct { unsigned char bytes[2][96]; unsigned size[2]; } neon_ecm_output;

unsigned neon_ecm_abi(void);
void neon_ecm_qos(neon_ecm_observation *out);
const char *neon_ecm_gmp_version(void);
neon_ecm_context *neon_ecm_create(unsigned width, neon_ecm_value modulus);
void neon_ecm_destroy(neon_ecm_context *ctx);
int neon_ecm_set(neon_ecm_context *ctx, unsigned index, const neon_ecm_value values[4],
             unsigned active);
/* arm:0=mpn,1=scalar26,2=NEON26,3=production-mpz,
 * 4=hybrid-scalar26,5=hybrid-NEON26,6=hybrid-layout-only.
 * operation:0=multiply,1=square. No executor integration.
 */
int neon_ecm_once(neon_ecm_context *ctx, unsigned arm, unsigned operation, unsigned index);
int neon_ecm_export(neon_ecm_context *ctx, neon_ecm_output *output);
/* Timing is available only to the separately admitted Stage A child. */
int neon_ecm_batch(neon_ecm_context *ctx, unsigned arm, unsigned operation,
               unsigned repeats, unsigned offset, neon_ecm_observation *out);
int neon_ecm_validate(neon_ecm_context *ctx, const neon_ecm_observation *out);
#endif
