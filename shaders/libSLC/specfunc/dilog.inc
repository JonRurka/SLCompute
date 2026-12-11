#ifndef _SLC_SPECFUNC_DILOG_INC_
#define _SLC_SPECFUNC_DILOG_INC_

#ifndef DILOG_LOG_1PLUSX_USE_GPU_IMPL
#define DILOG_LOG_1PLUSX_USE_GPU_IMPL true
#endif


/* -------------------------------------------------------------------------
 * slc_dilog_series_1 -- GSL port (dilog.c : dilog_series_1)
 *
 * Li₂(x) = Σ_{k=1}^∞ x^k/k²
 *
 * Recurrence: term_k = term_{k-1} · x · ((k−1)/k)²
 * Called only for x ∈ (0, 0.25]; converges to machine precision before k=53.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_dilog_series_1(bool compute_err, slc_type x)
{
    slc_type sum  = x;
    slc_type term = x;
    for (int k = 2; k < 60; k++) {
        slc_type rk = SLC_TYPE(k - 1) / SLC_TYPE(k);
        term *= x * rk * rk;
        sum  += term;
        if (FABS(term) < SLC_TYPE(SLC_DBL_EPSILON) * FABS(sum)) break;
    }
    slc_type val = sum;
    slc_type err = compute_err
        ? SLC_TYPE(2.0) * FABS(term) + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * slc_dilog_series_2_inner -- GSL port (dilog.c : series_2)
 *
 * Σ_{k=1}^∞ r^k / (k²(k+1))
 *
 * Accelerated inner series used by slc_dilog_series_2; called for r < 1.
 * Fixed bound of 50 iterations; converges well before that for r ≤ 0.5.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_dilog_series_2_inner(bool compute_err, slc_type r)
{
    slc_type rk  = r;
    slc_type sum = SLC_TYPE(0.5) * r;    /* k=1 term: r^1 / (1²·2) */
    for (int k = 2; k < 50; k++) {
        rk *= r;
        slc_type ds = rk / (SLC_TYPE(k) * SLC_TYPE(k) * SLC_TYPE(k + 1));
        sum += ds;
        if (FABS(ds) < SLC_TYPE(0.5) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(sum)) break;
    }
    slc_type err = compute_err ? SLC_TYPE(100.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(sum) : SLC_TYPE(0.0);
    return SLC_RESULT(sum, err);
}

/* -------------------------------------------------------------------------
 * slc_dilog_series_2 -- GSL port (dilog.c : dilog_series_2)
 *
 * Li₂(x) = 1 + (1−x)·log(1−x)/x + Σ_{k=1}^∞ x^k/(k²(k+1))
 *
 * Splits out one log term for faster convergence; assumes −1 < x < 1.
 * Near-zero branch (x ≤ 0.01) replaces log(1−x)/x with an 8-term Horner
 * to avoid cancellation.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_dilog_series_2(bool compute_err, slc_type x)
{
    slc_result cr = slc_dilog_series_2_inner(compute_err, x);

    /* t = (1−x)·log(1−x)/x
     * x > 0.01: direct log via slc_sf_log_1plusx(−x) = log(1−x)
     * x ≤ 0.01: 8-term Horner of −log(1−x)/x = Σ x^k/(k+1)
     *           avoids cancellation in log(1−x) ≈ −x near zero */
    slc_type t;
    if (x > SLC_TYPE(0.01)) {
        t = (SLC_TYPE(1.0) - x) * slc_sf_log_1plusx(DILOG_LOG_1PLUSX_USE_GPU_IMPL, -x) / x;
    } else {
        slc_type t68 = SLC_TYPE(1.0/6.0) + x * (SLC_TYPE(1.0/7.0) + x * SLC_TYPE(1.0/8.0));
        slc_type t38 = SLC_TYPE(1.0/3.0) + x * (SLC_TYPE(1.0/4.0) + x * (SLC_TYPE(1.0/5.0) + x * t68));
        t = (x - SLC_TYPE(1.0)) * (SLC_TYPE(1.0) + x * (SLC_TYPE(0.5) + x * t38));
    }

    slc_type val = cr.x + SLC_TYPE(1.0) + t;
    slc_type err = compute_err
        ? cr.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(t)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * slc_dilog_xge0 -- GSL port (dilog.c : dilog_xge0)
 *
 * Li₂(x) for x ≥ 0, via seven range branches:
 *   x > 2        → reflection: Li₂(1/x),   identity Li₂(x) = π²/3 − Li₂(1/x) − ½ln²x
 *   x > 1.01     → reflection: Li₂(1−1/x), identity Li₂(x) = π²/6 + Li₂(1−1/x) − ln(x)·ln(1−1/x) − ½ln²x
 *   x ∈ (1,1.01] → 8-term Taylor series around x = 1
 *   x == 1       → π²/6
 *   x ∈ (0.5,1)  → reflection: Li₂(1−x),  identity Li₂(x) = π²/6 − Li₂(1−x) − ln(x)·ln(1−x)
 *   x ∈ (0.25,0.5] → slc_dilog_series_2(x)
 *   x ∈ (0,0.25]   → slc_dilog_series_1(x)
 *   x == 0       → 0
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_dilog_xge0(bool compute_err, slc_type x)
{
    if (x > SLC_TYPE(2.0)) {
        slc_result ser = slc_dilog_series_2(compute_err, SLC_TYPE(1.0) / x);
        slc_type log_x = log(x);
        slc_type t1    = SLC_TYPE(M_PI*M_PI/3.0);
        slc_type t2    = ser.x;
        slc_type t3    = SLC_TYPE(0.5) * log_x * log_x;
        slc_type val   = t1 - t2 - t3;
        slc_type err   = compute_err
            ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(log_x) + ser.y
              + SLC_TYPE(SLC_DBL_EPSILON) * (FABS(t1) + FABS(t2) + FABS(t3))
              + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else if (x > SLC_TYPE(1.01)) {
        slc_result ser    = slc_dilog_series_2(compute_err, SLC_TYPE(1.0) - SLC_TYPE(1.0) / x);
        slc_type log_x    = log(x);
        slc_type log_term = log_x * (slc_sf_log_1plusx(DILOG_LOG_1PLUSX_USE_GPU_IMPL, -SLC_TYPE(1.0) / x) + SLC_TYPE(0.5) * log_x);
        slc_type t1       = SLC_TYPE(M_PI*M_PI/6.0);
        slc_type t2       = ser.x;
        slc_type t3       = log_term;
        slc_type val      = t1 + t2 - t3;
        slc_type err      = compute_err
            ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(log_x) + ser.y
              + SLC_TYPE(SLC_DBL_EPSILON) * (FABS(t1) + FABS(t2) + FABS(t3))
              + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else if (x > SLC_TYPE(1.0)) {
        /* 8-term Taylor series around x = 1; eps = x−1, lne = log(eps) */
        slc_type eps = x - SLC_TYPE(1.0);
        slc_type lne = log(eps);
        slc_type c0  =  SLC_TYPE(M_PI*M_PI/6.0);
        slc_type c1  =  (SLC_TYPE(1.0) - lne);
        slc_type c2  = -(SLC_TYPE(1.0) - SLC_TYPE(2.0)*lne) / SLC_TYPE(4.0);
        slc_type c3  =  (SLC_TYPE(1.0) - SLC_TYPE(3.0)*lne) / SLC_TYPE(9.0);
        slc_type c4  = -(SLC_TYPE(1.0) - SLC_TYPE(4.0)*lne) / SLC_TYPE(16.0);
        slc_type c5  =  (SLC_TYPE(1.0) - SLC_TYPE(5.0)*lne) / SLC_TYPE(25.0);
        slc_type c6  = -(SLC_TYPE(1.0) - SLC_TYPE(6.0)*lne) / SLC_TYPE(36.0);
        slc_type c7  =  (SLC_TYPE(1.0) - SLC_TYPE(7.0)*lne) / SLC_TYPE(49.0);
        slc_type c8  = -(SLC_TYPE(1.0) - SLC_TYPE(8.0)*lne) / SLC_TYPE(64.0);
        slc_type val = c0 + eps*(c1 + eps*(c2 + eps*(c3 + eps*(c4 + eps*(c5 + eps*(c6 + eps*(c7 + eps*c8)))))));
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else if (x == SLC_TYPE(1.0)) {
        slc_type val = SLC_TYPE(M_PI*M_PI/6.0);
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else if (x > SLC_TYPE(0.5)) {
        slc_result ser = slc_dilog_series_2(compute_err, SLC_TYPE(1.0) - x);
        slc_type log_x = log(x);
        slc_type t1    = SLC_TYPE(M_PI*M_PI/6.0);
        slc_type t2    = ser.x;
        slc_type t3    = log_x * slc_sf_log_1plusx(DILOG_LOG_1PLUSX_USE_GPU_IMPL, -x);
        slc_type val   = t1 - t2 - t3;
        slc_type err   = compute_err
            ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(log_x) + ser.y
              + SLC_TYPE(SLC_DBL_EPSILON) * (FABS(t1) + FABS(t2) + FABS(t3))
              + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else if (x > SLC_TYPE(0.25)) {
        return slc_dilog_series_2(compute_err, x);
    } else if (x > SLC_TYPE(0.0)) {
        return slc_dilog_series_1(compute_err, x);
    } else {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
}

/* -------------------------------------------------------------------------
 * slc_sf_dilog_r -- GSL port (dilog.c : gsl_sf_dilog_e)
 *
 * Li₂(x) for real x.
 *
 * x ≥ 0: direct call to slc_dilog_xge0
 * x < 0: reflection identity Li₂(x) = −Li₂(−x) + ½Li₂(x²)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_dilog_r(bool compute_err, slc_type x)
{
    if (x >= SLC_TYPE(0.0)) {
        return slc_dilog_xge0(compute_err, x);
    } else {
        slc_result d1 = slc_dilog_xge0(compute_err, -x);
        slc_result d2 = slc_dilog_xge0(compute_err, x * x);
        slc_type val  = -d1.x + SLC_TYPE(0.5) * d2.x;
        slc_type err  = compute_err
            ? d1.y + SLC_TYPE(0.5) * d2.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}
DEVICE_FUNC slc_type slc_sf_dilog(slc_type x) { return slc_sf_dilog_r(false, x).x; }

#endif
