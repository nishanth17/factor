/* Actual-state imports into the existing classical continuation owner. */
unsigned ecm_curve_family_continuation_abi(void) { return 1; }
unsigned ecm_curve_family_prepared_abi(void) { return 1; }

static int curve_family_import_curve(ecm_context *c, const ecm_value *fields,
                                unsigned cubic, unsigned long long b1,
                                unsigned long long b2, unsigned chunk,
                                unsigned batch, unsigned segment,
                                unsigned long long *incurred,
                                unsigned stop_after_one) {
    if (!incurred) return -1;
    *incurred = 0;
    if (!c || !fields || cubic > 1) return -1;
    for (unsigned i = 0; i < 5; ++i) if (!canonical(fields[i], 128)) return -1;
    int status = curve_begin_source(c, fields[0], NULL, b1, b2, chunk, batch, segment);
    if (status) return status;
    ecm_curve_state *w = c->curve;
    import_value(w->value[0], fields[1]); import_value(w->value[1], fields[2]);
    import_value(c->a24, fields[3]); import_value(c->curve_family_beta, fields[4]);
    if (mpz_cmp(w->value[0], c->n) >= 0 || mpz_cmp(w->value[1], c->n) >= 0 ||
        mpz_cmp(c->a24, c->n) >= 0 || mpz_cmp(c->curve_family_beta, c->n) >= 0 ||
        (!cubic && mpz_cmp_ui(c->curve_family_beta, 1))) goto refused;
    /* Imported state is already checked by its actual family producer. Repeat
     * unit/discriminant admission here; refusal never publishes a fake point. */
    for (unsigned i = 0; i < 2; ++i) {
        if (stop_after_one && !i) continue;
        ++*incurred; mpz_gcd(w->divisor, w->value[i], c->n);
        if (mpz_cmp_ui(w->divisor, 1)) goto refused;
    }
    if (cubic) {
        mpz_set(c->curve_family_alpha, c->a24); mpz_set_ui(c->a24, 0);
        ++*incurred; mpz_gcd(w->divisor, c->curve_family_beta, c->n);
        if (mpz_cmp_ui(w->divisor, 1)) goto refused;
        mpz_mul(c->scratch[0], c->curve_family_alpha, c->curve_family_alpha);
        mpz_mul_ui(c->scratch[1], c->curve_family_beta, 4);
        mpz_sub(c->scratch[0], c->scratch[0], c->scratch[1]);
    } else {
        mpz_mul_ui(c->scratch[0], c->a24, 4); mpz_sub_ui(c->scratch[0], c->scratch[0], 2);
        mpz_mul(c->scratch[0], c->scratch[0], c->scratch[0]);
        mpz_sub_ui(c->scratch[0], c->scratch[0], 4);
    }
    ++*incurred; mpz_gcd(w->divisor, c->scratch[0], c->n);
    if (mpz_cmp_ui(w->divisor, 1)) goto refused;
    c->curve_family_cubic = cubic;
    c->curve_family_stop_after_one = stop_after_one;
    w->info.phase = stop_after_one ? CS_ONE : CS_TWO_SETUP;
    w->info.setup_done = 1; w->info.boundary = 1;
    w->info.left = w->info.next = stop_after_one ? 2 : b1 + 1;
    w->info.hi = stop_after_one ? b1 + 1 : b2 + 1;
    w->info.work = *incurred; w->sigma = 0;
    return 0;
refused:
    ecm_abort(c);
    return -1;
}

int ecm_curve_family_continuation_begin(ecm_context *c, const ecm_value *fields,
                                unsigned cubic, unsigned long long b1,
                                unsigned long long b2, unsigned chunk,
                                unsigned batch, unsigned segment,
                                unsigned long long *incurred) {
    return curve_family_import_curve(c, fields, cubic, b1, b2, chunk, batch, segment,
                             incurred, 0);
}

int ecm_curve_family_prepared_begin(ecm_context *c, const ecm_value *fields,
                           unsigned long long b1, unsigned long long b2,
                           unsigned chunk, unsigned batch, unsigned segment,
                           unsigned long long *incurred) {
    return curve_family_import_curve(c, fields, 0, b1, b2, chunk, batch, segment, incurred, 1);
}
