/* Reference-only probe linked against pinned GMP-ECM. */
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include <gmp.h>
#include <ecm.h>

static double now(clockid_t clock)
{
    struct timespec ts;
    if (clock_gettime(clock, &ts) != 0) {
        perror("clock_gettime");
        exit(2);
    }
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static unsigned long number(const char *text)
{
    char *end;
    errno = 0;
    unsigned long value = strtoul(text, &end, 10);
    if (errno || end == text || *end || text[0] == '-') {
        fprintf(stderr, "invalid integer\n");
        exit(2);
    }
    return value;
}

int main(int argc, char **argv)
{
    if (argc != 4 && (argc != 5 || strcmp(argv[4], "--first") != 0)) {
        fprintf(stderr, "usage: gmp_ecm_probe B1 B2 REPR [--first] < cases\n");
        return 2;
    }
    int first_factor = argc == 5;
    unsigned long b1 = number(argv[1]), b2 = number(argv[2]);
    unsigned long repr = number(argv[3]);
    if (b1 < 2 || (b2 != 0 && b2 < b1) || repr > 4) {
        return 2;
    }

    double setup = now(CLOCK_MONOTONIC);
    mpz_t n, factor;
    ecm_params params;
    mpz_inits(n, factor, NULL);
    ecm_init(params);
    params->param = ECM_PARAM_SUYAMA;
    params->repr = (int)repr;
    params->S = 1;
    params->maxmem = 64 * 1024 * 1024;
    mpz_set_ui(params->B2, b2);
    printf("{\"version\": \"%s\", \"owner_setup\": %.9f}\n",
           ecm_version(), now(CLOCK_MONOTONIC) - setup);

    int result = 0;
    char line[512], modulus[410], sigma[22];
    while (fgets(line, sizeof(line), stdin)) {
        setup = now(CLOCK_MONOTONIC);
        ecm_reset(params);
        mpz_set_ui(factor, 0);
        if (sscanf(line, "%409s %21s", modulus, sigma) != 2 ||
            mpz_set_str(n, modulus, 10) ||
            mpz_set_str(params->sigma, sigma, 10) ||
            mpz_cmp_ui(n, 3) < 0 || mpz_even_p(n) ||
            mpz_cmp_ui(params->sigma, 6) < 0) {
            result = 2;
            break;
        }
        double preparation = now(CLOCK_MONOTONIC) - setup;
        double cpu = now(CLOCK_PROCESS_CPUTIME_ID);
        double wall = now(CLOCK_MONOTONIC);
        int outcome = ecm_factor(factor, n, (double)b1, params);
        wall = now(CLOCK_MONOTONIC) - wall;
        cpu = now(CLOCK_PROCESS_CPUTIME_ID) - cpu;
        if (outcome > 0 &&
            (mpz_cmp_ui(factor, 1) <= 0 || mpz_cmp(factor, n) >= 0 ||
             !mpz_divisible_p(n, factor))) {
            if (mpz_cmp(factor, n) != 0) {
                result = 2;
                break;
            }
        }
        gmp_printf("{\"sigma\": %s, \"preparation\": %.9f, "
                   "\"wall\": %.9f, \"cpu\": %.9f, \"outcome\": %d, "
                   "\"factor\": %Zd, \"stage_one_x\": %Zd}\n",
                   sigma, preparation, wall, cpu, outcome, factor, params->x);
        if (outcome < 0) {
            result = 1;
            break;
        }
        if (first_factor && outcome > 0 && mpz_cmp(factor, n) < 0) {
            break;
        }
    }

    double cleanup = now(CLOCK_MONOTONIC);
    ecm_clear(params);
    mpz_clears(n, factor, NULL);
    printf("{\"close\": %.9f}\n", now(CLOCK_MONOTONIC) - cleanup);
    return result;
}
