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
        if (FABS(term) < SLC_TYPE(SLC_EPSILON) * FABS(sum)) break;
    }
    slc_type val = sum;
    slc_type err = compute_err
        ? SLC_TYPE(2.0) * FABS(term) + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val)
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
        if (FABS(ds) < SLC_TYPE(0.5) * SLC_TYPE(SLC_EPSILON) * FABS(sum)) break;
    }
    slc_type err = compute_err ? SLC_TYPE(100.0) * SLC_TYPE(SLC_EPSILON) * FABS(sum) : SLC_TYPE(0.0);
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
        ? cr.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(t)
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
            ? SLC_TYPE(SLC_EPSILON) * FABS(log_x) + ser.y
              + SLC_TYPE(SLC_EPSILON) * (FABS(t1) + FABS(t2) + FABS(t3))
              + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val)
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
            ? SLC_TYPE(SLC_EPSILON) * FABS(log_x) + ser.y
              + SLC_TYPE(SLC_EPSILON) * (FABS(t1) + FABS(t2) + FABS(t3))
              + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val)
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
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else if (x == SLC_TYPE(1.0)) {
        slc_type val = SLC_TYPE(M_PI*M_PI/6.0);
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * val : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else if (x > SLC_TYPE(0.5)) {
        slc_result ser = slc_dilog_series_2(compute_err, SLC_TYPE(1.0) - x);
        slc_type log_x = log(x);
        slc_type t1    = SLC_TYPE(M_PI*M_PI/6.0);
        slc_type t2    = ser.x;
        slc_type t3    = log_x * slc_sf_log_1plusx(DILOG_LOG_1PLUSX_USE_GPU_IMPL, -x);
        slc_type val   = t1 - t2 - t3;
        slc_type err   = compute_err
            ? SLC_TYPE(SLC_EPSILON) * FABS(log_x) + ser.y
              + SLC_TYPE(SLC_EPSILON) * (FABS(t1) + FABS(t2) + FABS(t3))
              + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val)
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
            ? d1.y + SLC_TYPE(0.5) * d2.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}
DEVICE_FUNC slc_type slc_sf_dilog(slc_type x) { return slc_sf_dilog_r(false, x).x; }


/* -------------------------------------------------------------------------
 * Complex dilogarithm Li₂(z), z = x + iy
 *
 * Internal helpers (all return slc_vec2_result: .val=(re,im), .err=(re_err,im_err))
 * Ported from GSL dilog.c : dilogc_series_1/2/3, dilogc_fundamental,
 * dilogc_unitdisk, gsl_sf_complex_dilog_xy_e.
 * ------------------------------------------------------------------------- */

/* dilogc_series_1: Li₂(z) direct series Σ z^k/k², r ≤ 0.25
 * Uses angle-recurrence on (ck,sk) = (cos(kθ), sin(kθ)) to avoid trig per step. */
DEVICE_FUNC slc_vec2_result slc_dilogc_series_1(bool compute_err, slc_type r, slc_type x, slc_type y)
{
    slc_type cos_theta = x / r;
    slc_type sin_theta = y / r;
    slc_type alpha = SLC_TYPE(1.0) - cos_theta;  /* 1 - cos(θ) */
    slc_type beta  = sin_theta;                   /* sin(θ) */
    slc_type ck = cos_theta;   /* cos(kθ), k=1 */
    slc_type sk = sin_theta;   /* sin(kθ), k=1 */
    slc_type rk = r;           /* r^k,     k=1 */
    slc_type real_sum = r * ck;
    slc_type imag_sum = r * sk;
    for (int k = 2; k < 100; k++) {
        /* angle recurrence: cos((k)θ) = cos((k-1)θ)cosθ - sin((k-1)θ)sinθ */
        slc_type ck_tmp = ck;
        ck = ck - (alpha * ck + beta * sk);
        sk = sk - (alpha * sk - beta * ck_tmp);
        rk *= r;
        slc_type kk = SLC_TYPE(k) * SLC_TYPE(k);
        slc_type dr = rk / kk * ck;
        slc_type di = rk / kk * sk;
        real_sum += dr;
        imag_sum += di;
        if ((dr*dr + di*di) < SLC_TYPE(SLC_EPSILON) * SLC_TYPE(SLC_EPSILON)
                              * (real_sum*real_sum + imag_sum*imag_sum)) break;
    }
    slc_vec2_type val = slc_vec2_type(real_sum, imag_sum);
    /* accumulated rounding: 2·kmax·ε·|sum|; kmax ≤ 65 for r ≤ 0.25, use 100 */
    slc_vec2_type err = compute_err
        ? slc_vec2_type(SLC_TYPE(2.0) * SLC_TYPE(100.0) * SLC_TYPE(SLC_EPSILON) * FABS(real_sum),
                        SLC_TYPE(2.0) * SLC_TYPE(100.0) * SLC_TYPE(SLC_EPSILON) * FABS(imag_sum))
        : slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0));
    return slc_vec2_result(val, err);
}

/* slc_dilogc_series_2: Li₂(z) = 1 + (1−z)ln(1−z)/z + Σ_{k=1}^∞ z^k/(k²(k+1))
 *
 * Folds series_2_c (GSL inner helper) directly into this function.
 * Same angle-recurrence as series_1; term denominator is k²(k+1) instead of k².
 * GSL's dynamic kmax = 30 + int(18/−log(r)) reaches ~900 at r=0.98 for double
 * precision; fixed bound of 300 is used here — sufficient for float, and covers
 * double for r ≤ ~0.94 where the convergence check exits well before the bound.
 * Uses slc_sf_complex_log_gsl to compute ln(1−z) = log((1−x) − iy). */
DEVICE_FUNC slc_vec2_result slc_dilogc_series_2(bool compute_err, slc_type r, slc_type x, slc_type y)
{
    if (r == SLC_TYPE(0.0))
        return slc_vec2_result(slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)),
                               slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));

    /* --- series_2_c: Σ z^k / (k²(k+1)) --- */
    slc_type cos_theta = x / r;
    slc_type sin_theta = y / r;
    slc_type alpha = SLC_TYPE(1.0) - cos_theta;
    slc_type beta  = sin_theta;
    slc_type ck = cos_theta;
    slc_type sk = sin_theta;
    slc_type rk = r;
    slc_type sum_re = SLC_TYPE(0.5) * r * ck;   /* k=1: r/(1²·2) */
    slc_type sum_im = SLC_TYPE(0.5) * r * sk;
    for (int k = 2; k < 300; k++) {
        slc_type ck_tmp = ck;
        ck = ck - (alpha * ck + beta * sk);
        sk = sk - (alpha * sk - beta * ck_tmp);
        rk *= r;
        slc_type denom = SLC_TYPE(k) * SLC_TYPE(k) * (SLC_TYPE(k) + SLC_TYPE(1.0));
        slc_type dr = rk / denom * ck;
        slc_type di = rk / denom * sk;
        sum_re += dr;
        sum_im += di;
        if ((dr*dr + di*di) < SLC_TYPE(SLC_EPSILON) * SLC_TYPE(SLC_EPSILON)
                              * (sum_re*sum_re + sum_im*sum_im)) break;
    }
    slc_type sum_re_err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(300.0) * SLC_TYPE(SLC_EPSILON) * FABS(sum_re) : SLC_TYPE(0.0);
    slc_type sum_im_err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(300.0) * SLC_TYPE(SLC_EPSILON) * FABS(sum_im) : SLC_TYPE(0.0);

    /* --- ln(1−z)/z, then (1−z)·ln(1−z)/z --- */
    slc_vec2_result ln_omz = slc_sf_complex_log_gsl(compute_err, SLC_TYPE(1.0) - x, -y);
    slc_type r2   = r * r;
    slc_type t_x  = ( ln_omz.val.x * x + ln_omz.val.y * y) / r2;
    slc_type t_y  = (-ln_omz.val.x * y + ln_omz.val.y * x) / r2;
    slc_type rx   = (SLC_TYPE(1.0) - x) * t_x + y * t_y;
    slc_type ry   = (SLC_TYPE(1.0) - x) * t_y - y * t_x;

    slc_type re_val = sum_re + rx + SLC_TYPE(1.0);
    slc_type im_val = sum_im + ry;
    slc_vec2_type val = slc_vec2_type(re_val, im_val);
    slc_vec2_type err = compute_err
        ? slc_vec2_type(sum_re_err + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * (FABS(re_val) + FABS(rx)),
                        sum_im_err + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * (FABS(im_val) + FABS(ry)))
        : slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0));
    return slc_vec2_result(val, err);
}

/* slc_dilogc_series_3: Li₂(z) near-unit-circle Taylor in a=ln(r), 7-term expansion.
 * GSL port: dilog.c:389 (dilogc_series_3).
 *
 * Moments H_n(θ) = (d^n/da^n) Li₂(e^(a+iθ))|_{a=0}:
 *   H_0: Re = π²/6 + (θ²−2π|θ|)/4,  Im = Cl₂(θ)
 *   H_1: Re = −½ln(2(1−cosθ)),       Im = atan2(sinθ, 1−cosθ)
 *   H_2: Re = −½,                     Im = ½sinθ/(1−cosθ)
 *   H_3: Re = −½/(1−cosθ),            Im = 0
 *   H_4: Re = 0,                      Im = −½sinθ/(1−cosθ)²
 *   H_5: Re = ½(2+cosθ)/(1−cosθ)²,   Im = 0
 *   H_6: Re = 0,                      Im = ½sinθ/(1−cosθ)⁵·(8(1−cosθ)−sin²θ(3+cosθ)) */
DEVICE_FUNC slc_vec2_result slc_dilogc_series_3(bool compute_err, slc_type r, slc_type x, slc_type y)
{
    slc_type theta     = atan2(y, x);
    slc_type cos_theta = x / r;
    slc_type sin_theta = y / r;
    slc_type a         = log(r);
    slc_type omc       = SLC_TYPE(1.0) - cos_theta;    /* 1 − cos(θ) */
    slc_type omc2      = omc * omc;

    /* H_0 */
    slc_type H_re0 = SLC_TYPE(M_PI*M_PI/6.0)
                   + SLC_TYPE(0.25)*(theta*theta - SLC_TYPE(2.0)*SLC_TYPE(M_PI)*FABS(theta));
    slc_result cl  = slc_sf_clausen_r(compute_err, theta);
    slc_type H_im0 = cl.x;

    /* H_1 */
    slc_type H_re1 = -SLC_TYPE(0.5) * log(SLC_TYPE(2.0) * omc);
    slc_type H_im1 = -atan2(-sin_theta, omc);  /* = atan2(sinθ, 1−cosθ) */

    /* H_2 */
    slc_type H_re2 = -SLC_TYPE(0.5);
    slc_type H_im2 =  SLC_TYPE(0.5) * sin_theta / omc;

    /* H_3 (im=0) */
    slc_type H_re3 = -SLC_TYPE(0.5) / omc;

    /* H_4 (re=0) */
    slc_type H_im4 = -SLC_TYPE(0.5) * sin_theta / omc2;

    /* H_5 (im=0) */
    slc_type H_re5 =  SLC_TYPE(0.5) * (SLC_TYPE(2.0) + cos_theta) / omc2;

    /* H_6 (re=0); denominator is (1−cosθ)⁵ = omc2²·omc */
    slc_type H_im6 =  SLC_TYPE(0.5) * sin_theta / (omc2 * omc2 * omc)
                   * (SLC_TYPE(8.0)*omc - sin_theta*sin_theta*(SLC_TYPE(3.0)+cos_theta));

    /* Σ_{n=0}^{6} a^n/n! · H_n; zero H components skipped */
    slc_type t      = a;                            /* a^1/1! */
    slc_type sum_re = H_re0 + t * H_re1;
    slc_type sum_im = H_im0 + t * H_im1;
    t *= a * SLC_TYPE(0.5);                         /* a^2/2! */
    sum_re += t * H_re2;
    sum_im += t * H_im2;
    t *= a / SLC_TYPE(3.0);                         /* a^3/3! */
    sum_re += t * H_re3;
    /* H_im3 = 0 */
    t *= a * SLC_TYPE(0.25);                        /* a^4/4! */
    /* H_re4 = 0 */
    sum_im += t * H_im4;
    t *= a / SLC_TYPE(5.0);                         /* a^5/5! */
    sum_re += t * H_re5;
    /* H_im5 = 0 */
    t *= a / SLC_TYPE(6.0);                         /* a^6/6! */
    /* H_re6 = 0 */
    sum_im += t * H_im6;

    slc_type tail = FABS(t);    /* |a^6/6!|: truncation bound */
    slc_vec2_type val = slc_vec2_type(sum_re, sum_im);
    /* GSL error: 2·6·ε·|sum| + |a^6/6!|; imaginary also adds Clausen error */
    slc_vec2_type err = compute_err
        ? slc_vec2_type(SLC_TYPE(12.0)*SLC_TYPE(SLC_EPSILON)*FABS(sum_re) + tail,
                        SLC_TYPE(12.0)*SLC_TYPE(SLC_EPSILON)*FABS(sum_im) + cl.y + tail)
        : slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0));
    return slc_vec2_result(val, err);
}

/* slc_dilogc_fundamental: dispatcher → series_3 (r>0.98), series_2 (r>0.25), series_1 (else)
 * GSL port: dilog.c:468 (dilogc_fundamental). */
DEVICE_FUNC slc_vec2_result slc_dilogc_fundamental(bool compute_err, slc_type r, slc_type x, slc_type y)
{
    if (r > SLC_TYPE(0.98))
        return slc_dilogc_series_3(compute_err, r, x, y);
    else if (r > SLC_TYPE(0.25))
        return slc_dilogc_series_2(compute_err, r, x, y);
    else
        return slc_dilogc_series_1(compute_err, r, x, y);
}

/* slc_dilogc_unitdisk: Li₂(z) for |z|<1; reflects z near 1 via Li₂(z)=−Li₂(1−z)+ζ(2)−ln(z)ln(1−z)
 * GSL port: dilog.c:487 (dilogc_unitdisk).
 *
 * When x > 0.732, z is too close to 1 for the direct series.  The magic value
 * 0.732 guarantees that the reflected point w=1−z satisfies |w|<0.732 as well,
 * so the recursive call always lands in the direct-series region. */
DEVICE_FUNC slc_vec2_result slc_dilogc_unitdisk(bool compute_err, slc_type x, slc_type y)
{
    slc_type r = sqrt(x*x + y*y);

    if (x > SLC_TYPE(0.732))
    {
        /* Reflect: w = 1 − z */
        slc_type x_tmp = SLC_TYPE(1.0) - x;
        slc_type y_tmp = -y;
        slc_type r_tmp = sqrt(x_tmp*x_tmp + y_tmp*y_tmp);

        slc_vec2_result tmp = slc_dilogc_fundamental(compute_err, r_tmp, x_tmp, y_tmp);

        slc_type lnz    =  log(r);               /* log|z|   */
        slc_type lnomz  =  log(r_tmp);           /* log|1−z| */
        slc_type argz   =  atan2(y,     x);      /* arg(z)   */
        slc_type argomz =  atan2(y_tmp, x_tmp);  /* arg(1−z) */

        slc_type zeta2  = SLC_TYPE(M_PI*M_PI/6.0);

        slc_type re_val = -tmp.val.x + zeta2 - lnz*lnomz + argz*argomz;
        slc_type im_val = -tmp.val.y - argz*lnomz - argomz*lnz;

        slc_vec2_type val = slc_vec2_type(re_val, im_val);
        slc_vec2_type err = compute_err
            ? slc_vec2_type(
                tmp.err.x + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(zeta2 + FABS(lnz*lnomz) + FABS(argz*argomz)),
                tmp.err.y + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(FABS(argz*lnomz) + FABS(argomz*lnz)))
            : slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0));
        return slc_vec2_result(val, err);
    }
    else
    {
        return slc_dilogc_fundamental(compute_err, r, x, y);
    }
}

/* slc_sf_complex_dilog_xy_r: Li₂(x+iy), Cartesian input.
 * GSL port: dilog.c:553 (gsl_sf_complex_dilog_xy_e).
 *
 * Four branches:
 *   y == 0           → real dilog; Im = −π ln x for x ≥ 1 (branch cut), else 0
 *   |r²−1| < ε       → on unit circle: Lewin A.2.4.1/A.2.4.2
 *   r² < 1           → slc_dilogc_unitdisk
 *   r² > 1           → invert z→1/z̄, call unitdisk, unwind Li₂(z)+Li₂(1/z)=−ζ(2)−½ln(−z)² */
DEVICE_FUNC slc_vec2_result slc_sf_complex_dilog_xy_r(bool compute_err, slc_type x, slc_type y)
{
    slc_type zeta2 = SLC_TYPE(M_PI*M_PI/6.0);
    slc_type r2    = x*x + y*y;

    if (y == SLC_TYPE(0.0))
    {
        slc_result re = slc_sf_dilog_r(compute_err, x);
        slc_type im_val = (x >= SLC_TYPE(1.0))
                        ? -SLC_TYPE(M_PI) * log(x)
                        : SLC_TYPE(0.0);
        slc_type im_err = compute_err
                        ? SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*FABS(im_val)
                        : SLC_TYPE(0.0);
        return slc_vec2_result(slc_vec2_type(re.x, im_val), slc_vec2_type(re.y, im_err));
    }
    else if (FABS(r2 - SLC_TYPE(1.0)) < SLC_TYPE(SLC_EPSILON))
    {
        /* On unit circle: Lewin A.2.4.1/2 */
        slc_type theta  = atan2(y, x);
        slc_type term1  = theta*theta * SLC_TYPE(0.25);
        slc_type term2  = SLC_TYPE(M_PI) * FABS(theta) * SLC_TYPE(0.5);
        slc_type re_val = zeta2 + term1 - term2;
        slc_type re_err = compute_err
                        ? SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(zeta2 + term1 + term2)
                        : SLC_TYPE(0.0);
        slc_result cl   = slc_sf_clausen_r(compute_err, theta);
        return slc_vec2_result(slc_vec2_type(re_val, cl.x), slc_vec2_type(re_err, cl.y));
    }
    else if (r2 < SLC_TYPE(1.0))
    {
        return slc_dilogc_unitdisk(compute_err, x, y);
    }
    else
    {
        /* Outside unit disk: map z → 1/z̄ = (x,−y)/r², call unitdisk, unwind */
        slc_type x_tmp = x / r2;
        slc_type y_tmp = -y / r2;

        slc_vec2_result tmp = slc_dilogc_unitdisk(compute_err, x_tmp, y_tmp);

        /* ln(−z) = ln|z| + i·sgn(θ)·(|θ|−π) */
        slc_type theta      = atan2(y, x);
        slc_type theta_abs  = FABS(theta);
        slc_type theta_sgn  = (theta < SLC_TYPE(0.0)) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);
        slc_type lmz_re     = SLC_TYPE(0.5) * log(r2);          /* log|z| */
        slc_type lmz_im     = theta_sgn * (theta_abs - SLC_TYPE(M_PI));
        slc_type lmz2_re    = lmz_re*lmz_re - lmz_im*lmz_im;
        slc_type lmz2_im    = SLC_TYPE(2.0)*lmz_re*lmz_im;

        slc_type re_val = -tmp.val.x - SLC_TYPE(0.5)*lmz2_re - zeta2;
        slc_type im_val = -tmp.val.y - SLC_TYPE(0.5)*lmz2_im;

        slc_vec2_type val = slc_vec2_type(re_val, im_val);
        slc_vec2_type err = compute_err
            ? slc_vec2_type(
                tmp.err.x + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(SLC_TYPE(0.5)*FABS(lmz2_re) + zeta2),
                tmp.err.y + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*FABS(lmz2_im))
            : slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0));
        return slc_vec2_result(val, err);
    }
}
DEVICE_FUNC slc_vec2_type slc_sf_complex_dilog_xy(slc_type x, slc_type y) { return slc_sf_complex_dilog_xy_r(false, x, y).val; }

/* slc_sf_complex_dilog_r: Li₂(r·e^(iθ)), polar input.
 * GSL port: dilog.c:624 (gsl_sf_complex_dilog_e). */
DEVICE_FUNC slc_vec2_result slc_sf_complex_dilog_r(bool compute_err, slc_type r, slc_type theta)
{
    slc_type x = r * cos(theta);
    slc_type y = r * sin(theta);
    return slc_sf_complex_dilog_xy_r(compute_err, x, y);
}
DEVICE_FUNC slc_vec2_type slc_sf_complex_dilog(slc_type r, slc_type theta) { return slc_sf_complex_dilog_r(false, r, theta).val; }

#endif
