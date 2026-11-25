/* Generated from Factor's verified ecm.prac scalar certificates.
 * Regenerate with word_ecm_plan --chains-output. */
static nqs_ecm_point generated_multiply(nqs_ecm_point p,
    uint32_t scalar, uint64_t a24, const reducer *m) {
#if NQS_GENERATED_WORD_LADDER
    return generated_ladder(p, scalar, a24, m);
#else
    if (!p.x || !p.z) return generated_ladder(p, scalar, a24, m);
    switch (scalar) {
    case 1: { /* binary */
        return p;
    }
    case 2: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        if (!(v1.x | v1.z))
            return generated_ladder(p, scalar, a24, m);
        return v1;
    }
    case 3: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v1, v0, v0, m);
        if (!(v2.x | v2.z))
            return generated_ladder(p, scalar, a24, m);
        return v2;
    }
    case 5: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v1, v2, v0, m);
        if (!(v3.x | v3.z))
            return generated_ladder(p, scalar, a24, m);
        return v3;
    }
    case 7: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v1, v3, v2, m);
        if (!(v4.x | v4.z))
            return generated_ladder(p, scalar, a24, m);
        return v4;
    }
    case 11: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_double(v1, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v2, m);
        if (!(v5.x | v5.z))
            return generated_ladder(p, scalar, a24, m);
        return v5;
    }
    case 13: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v1, v2, v0, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v1, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v2, m);
        if (!(v5.x | v5.z))
            return generated_ladder(p, scalar, a24, m);
        return v5;
    }
    case 16: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_double(v1, a24, m);
        nqs_ecm_point v3 = generated_double(v2, a24, m);
        nqs_ecm_point v4 = generated_double(v3, a24, m);
        if (!(v4.x | v4.z))
            return generated_ladder(p, scalar, a24, m);
        return v4;
    }
    case 17: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v1, v2, v0, m);
        nqs_ecm_point v4 = generated_double(v2, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v0, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v3, m);
        if (!(v6.x | v6.z))
            return generated_ladder(p, scalar, a24, m);
        return v6;
    }
    case 19: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v1, v3, v2, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v1, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v3, m);
        if (!(v6.x | v6.z))
            return generated_ladder(p, scalar, a24, m);
        return v6;
    }
    case 23: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_double(v1, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v0, m);
        nqs_ecm_point v5 = generated_double(v3, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v0, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v4, m);
        if (!(v7.x | v7.z))
            return generated_ladder(p, scalar, a24, m);
        return v7;
    }
    case 25: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v3, v1, v2, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v1, v4, v3, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v1, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v4, m);
        if (!(v7.x | v7.z))
            return generated_ladder(p, scalar, a24, m);
        return v7;
    }
    case 27: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v1, v3, v2, m);
        nqs_ecm_point v5 = generated_double(v3, a24, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v2, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v4, m);
        if (!(v7.x | v7.z))
            return generated_ladder(p, scalar, a24, m);
        return v7;
    }
    case 29: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_double(v1, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v2, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v3, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v4, m);
        if (!(v7.x | v7.z))
            return generated_ladder(p, scalar, a24, m);
        return v7;
    }
    case 31: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v1, v3, v2, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v1, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v3, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v4, m);
        if (!(v7.x | v7.z))
            return generated_ladder(p, scalar, a24, m);
        return v7;
    }
    case 32: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_double(v1, a24, m);
        nqs_ecm_point v3 = generated_double(v2, a24, m);
        nqs_ecm_point v4 = generated_double(v3, a24, m);
        nqs_ecm_point v5 = generated_double(v4, a24, m);
        if (!(v5.x | v5.z))
            return generated_ladder(p, scalar, a24, m);
        return v5;
    }
    case 37: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_double(v1, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v4, v3, v2, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v3, v5, v4, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v6, v5, v3, m);
        if (!v6.x || !v6.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v5, v7, v6, m);
        if (!(v8.x | v8.z))
            return generated_ladder(p, scalar, a24, m);
        return v8;
    }
    case 41: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v3, v1, v2, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v1, v4, v3, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v1, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v4, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v5, m);
        if (!(v8.x | v8.z))
            return generated_ladder(p, scalar, a24, m);
        return v8;
    }
    case 43: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v1, v2, v0, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v3, v2, v1, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v2, v4, v3, m);
        nqs_ecm_point v6 = generated_double(v4, a24, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v3, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v5, m);
        if (!(v8.x | v8.z))
            return generated_ladder(p, scalar, a24, m);
        return v8;
    }
    case 47: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_double(v1, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v2, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v3, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v4, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v5, m);
        if (!(v8.x | v8.z))
            return generated_ladder(p, scalar, a24, m);
        return v8;
    }
    case 49: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v1, v2, v0, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v1, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v4, v3, v2, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v3, v5, v4, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v3, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v5, m);
        if (!(v8.x | v8.z))
            return generated_ladder(p, scalar, a24, m);
        return v8;
    }
    case 53: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v1, v2, v0, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v1, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v2, v4, v3, m);
        nqs_ecm_point v6 = generated_double(v4, a24, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v3, v6, v5, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v7, v6, v3, m);
        if (!v7.x || !v7.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v6, v8, v7, m);
        if (!(v9.x | v9.z))
            return generated_ladder(p, scalar, a24, m);
        return v9;
    }
    case 59: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v1, v0, v0, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v3 = generated_add(v0, v2, v1, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v4, v3, v2, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v3, v5, v4, m);
        nqs_ecm_point v7 = generated_double(v5, a24, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v4, m);
        if (!v6.x || !v6.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v6, m);
        if (!(v9.x | v9.z))
            return generated_ladder(p, scalar, a24, m);
        return v9;
    }
    case 60: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_double(v1, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v4, v3, v2, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v3, v5, v4, m);
        nqs_ecm_point v7 = generated_double(v6, a24, m);
        nqs_ecm_point v8 = generated_double(v7, a24, m);
        if (!(v8.x | v8.z))
            return generated_ladder(p, scalar, a24, m);
        return v8;
    }
    case 61: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v1, v0, v0, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v3 = generated_add(v0, v2, v1, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v0, m);
        nqs_ecm_point v5 = generated_double(v3, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v0, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v4, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v5, m);
        if (!v6.x || !v6.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v6, m);
        if (!(v9.x | v9.z))
            return generated_ladder(p, scalar, a24, m);
        return v9;
    }
    case 64: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_double(v1, a24, m);
        nqs_ecm_point v3 = generated_double(v2, a24, m);
        nqs_ecm_point v4 = generated_double(v3, a24, m);
        nqs_ecm_point v5 = generated_double(v4, a24, m);
        nqs_ecm_point v6 = generated_double(v5, a24, m);
        if (!(v6.x | v6.z))
            return generated_ladder(p, scalar, a24, m);
        return v6;
    }
    case 67: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v1, v3, v2, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v1, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v3, m);
        nqs_ecm_point v7 = generated_double(v5, a24, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v3, m);
        if (!v6.x || !v6.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v6, m);
        if (!(v9.x | v9.z))
            return generated_ladder(p, scalar, a24, m);
        return v9;
    }
    case 71: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v1, v3, v2, m);
        nqs_ecm_point v5 = generated_double(v3, a24, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v2, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v4, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v5, m);
        if (!v6.x || !v6.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v6, m);
        if (!(v9.x | v9.z))
            return generated_ladder(p, scalar, a24, m);
        return v9;
    }
    case 73: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v1, v2, v0, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v1, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v2, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v3, m);
        nqs_ecm_point v7 = generated_double(v5, a24, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v3, m);
        if (!v6.x || !v6.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v6, m);
        if (!(v9.x | v9.z))
            return generated_ladder(p, scalar, a24, m);
        return v9;
    }
    case 79: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v1, v2, v0, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v1, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v2, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v5, v4, v3, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v4, v6, v5, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v4, m);
        if (!v6.x || !v6.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v6, m);
        if (!(v9.x | v9.z))
            return generated_ladder(p, scalar, a24, m);
        return v9;
    }
    case 81: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v1, v3, v2, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v1, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v3, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v4, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v5, m);
        if (!v6.x || !v6.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v6, m);
        if (!(v9.x | v9.z))
            return generated_ladder(p, scalar, a24, m);
        return v9;
    }
    case 83: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v3, v2, v1, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v1, v3, v2, m);
        nqs_ecm_point v6 = generated_add(v5, v4, v0, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v4, v6, v5, m);
        nqs_ecm_point v8 = generated_double(v6, a24, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v5, m);
        if (!v7.x || !v7.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v10 = generated_add(v8, v9, v7, m);
        if (!(v10.x | v10.z))
            return generated_ladder(p, scalar, a24, m);
        return v10;
    }
    case 89: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v1, v2, v0, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v1, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v2, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v3, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v4, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v5, m);
        if (!v6.x || !v6.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v6, m);
        if (!(v9.x | v9.z))
            return generated_ladder(p, scalar, a24, m);
        return v9;
    }
    case 97: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v3, v1, v2, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v1, v4, v3, m);
        nqs_ecm_point v6 = generated_double(v4, a24, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v3, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v6, v7, v5, m);
        if (!v6.x || !v6.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v6, m);
        if (!v7.x || !v7.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v10 = generated_add(v8, v9, v7, m);
        if (!(v10.x | v10.z))
            return generated_ladder(p, scalar, a24, m);
        return v10;
    }
    case 101: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v1, v3, v2, m);
        nqs_ecm_point v5 = generated_double(v3, a24, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v2, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v6, v5, v4, m);
        if (!v6.x || !v6.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v5, v7, v6, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v5, m);
        if (!v7.x || !v7.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v10 = generated_add(v8, v9, v7, m);
        if (!(v10.x | v10.z))
            return generated_ladder(p, scalar, a24, m);
        return v10;
    }
    case 103: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v1, v2, v0, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v2, v3, v1, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v4, v3, v2, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v3, v5, v4, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v3, m);
        nqs_ecm_point v8 = generated_double(v6, a24, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v3, m);
        if (!v7.x || !v7.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v10 = generated_add(v8, v9, v7, m);
        if (!(v10.x | v10.z))
            return generated_ladder(p, scalar, a24, m);
        return v10;
    }
    case 107: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v1, v3, v2, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v1, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v4, v5, v3, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v5, v6, v4, m);
        nqs_ecm_point v8 = generated_double(v6, a24, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v7, v8, v4, m);
        if (!v7.x || !v7.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v10 = generated_add(v8, v9, v7, m);
        if (!(v10.x | v10.z))
            return generated_ladder(p, scalar, a24, m);
        return v10;
    }
    case 109: { /* prac */
        nqs_ecm_point v0 = p;
        nqs_ecm_point v1 = generated_double(v0, a24, m);
        nqs_ecm_point v2 = generated_add(v0, v1, v0, m);
        nqs_ecm_point v3 = generated_add(v2, v1, v0, m);
        if (!v2.x || !v2.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v4 = generated_add(v1, v3, v2, m);
        if (!v1.x || !v1.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v5 = generated_add(v3, v4, v1, m);
        if (!v3.x || !v3.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v6 = generated_add(v5, v4, v3, m);
        if (!v5.x || !v5.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v7 = generated_add(v4, v6, v5, m);
        if (!v4.x || !v4.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v8 = generated_add(v7, v6, v4, m);
        if (!v7.x || !v7.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v9 = generated_add(v6, v8, v7, m);
        if (!v6.x || !v6.z)
            return generated_ladder(p, scalar, a24, m);
        nqs_ecm_point v10 = generated_add(v8, v9, v6, m);
        if (!(v10.x | v10.z))
            return generated_ladder(p, scalar, a24, m);
        return v10;
    }
    default: return generated_ladder(p, scalar, a24, m);
    }
#endif
}
#if NQS_GENERATED_SHARED_BABIES
static int generated_shared_babies(nqs_generated_work *w,
    nqs_ecm_point p, uint64_t a24, nqs_ecm_point *stride) {
    const reducer *m = &w->mod;
    if (!p.x || !p.z) return 0;
    nqs_ecm_point v1 = p;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v2 = generated_double(v1, a24, m);
    if (!(v2.x | v2.z)) return 0;
    if (!v1.x || !v1.z) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v3 = generated_add(v2, v1, v1, m);
    if (!(v3.x | v3.z)) return 0;
    if (!v1.x || !v1.z) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v5 = generated_add(v3, v2, v1, m);
    if (!(v5.x | v5.z)) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v6 = generated_double(v3, a24, m);
    if (!(v6.x | v6.z)) return 0;
    if (!v3.x || !v3.z) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v7 = generated_add(v5, v2, v3, m);
    if (!(v7.x | v7.z)) return 0;
    if (!v1.x || !v1.z) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v11 = generated_add(v6, v5, v1, m);
    if (!(v11.x | v11.z)) return 0;
    if (!v1.x || !v1.z) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v13 = generated_add(v7, v6, v1, m);
    if (!(v13.x | v13.z)) return 0;
    if (!v5.x || !v5.z) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v17 = generated_add(v11, v6, v5, m);
    if (!(v17.x | v17.z)) return 0;
    if (!v7.x || !v7.z) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v19 = generated_add(v13, v6, v7, m);
    if (!(v19.x | v19.z)) return 0;
    if (!v11.x || !v11.z) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v23 = generated_add(v17, v6, v11, m);
    if (!(v23.x | v23.z)) return 0;
    if (!v17.x || !v17.z) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v29 = generated_add(v23, v6, v17, m);
    if (!(v29.x | v29.z)) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v4 = generated_double(v2, a24, m);
    if (!(v4.x | v4.z)) return 0;
    if (!v4.x || !v4.z) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v30 = generated_add(v17, v13, v4, m);
    if (!(v30.x | v30.z)) return 0;
    if (generated_poll(w)) return -1;
    nqs_ecm_point v60 = generated_double(v30, a24, m);
    if (!(v60.x | v60.z)) return 0;
    w->scratch->baby[0] = v1;
    w->scratch->baby[1] = v7;
    w->scratch->baby[2] = v11;
    w->scratch->baby[3] = v13;
    w->scratch->baby[4] = v17;
    w->scratch->baby[5] = v19;
    w->scratch->baby[6] = v23;
    w->scratch->baby[7] = v29;
    *stride = v60;
    generated_count(w, 9);
    return 1;
}
#endif
