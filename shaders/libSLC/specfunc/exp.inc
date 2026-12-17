#ifndef _SLC_SPECFUNC_EXP_INC_
#define _SLC_SPECFUNC_EXP_INC_


#ifndef SLC_SF_EXPM1_USE_GPU_IMPL
#define SLC_SF_EXPM1_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_EXPREL_USE_GPU_IMPL
#define SLC_SF_EXPREL_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_EXPREL_2_USE_GPU_IMPL
#define SLC_SF_EXPREL_2_USE_GPU_IMPL false
#endif




/* Exponential functions (gsl_sf_exp) */

/* -------------------------------------------------------------------------
 * slc_sf_exp_mult_r -- y·eˣ with overflow/underflow handling
 *
 * GSL reference: gsl/specfunc/exp.c : gsl_sf_exp_mult_e
 *
 * Branches:
 *   y == 0                               : 0
 *   |x| < 0.5·LOG_MAX  &&  |y| safely   : y·exp(x),  err = (2+|x|)·eps·|val|
 *   lnr = x+log|y| > LOG_MAX - 0.01     : NAN  (overflow)
 *   lnr < LOG_MIN + 0.01                : 0    (underflow; Divergence: GSL UNDERFLOW_ERROR)
 *   otherwise (log-domain split)        : sign(y)·exp(M+N)·exp(a+b),
 *                                         M=floor(x), N=floor(log|y|), a=x-M, b=log|y|-N
 *                                         err = (berr + 2·eps·(M+N+1))·|val|
 *
 * Dependencies: SLC_LOG_MAX, SLC_LOG_MIN, SLC_SQRT_MAX, SLC_SQRT_MIN,
 *               SLC_EPSILON, SLC_NAN, SLC_SIGN, FABS, exp, log, floor,
 *               SLC_TYPE, SLC_RESULT, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_exp_mult_r(bool compute_err, slc_type x, slc_type y)
{
    slc_type EPS = SLC_TYPE(SLC_EPSILON);
    slc_type ay  = FABS(y);

    if (y == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));

    if (   x < SLC_TYPE(0.5) * SLC_TYPE(SLC_LOG_MAX)
        && x > SLC_TYPE(0.5) * SLC_TYPE(SLC_LOG_MIN)
        && ay < SLC_TYPE(0.8) * SLC_TYPE(SLC_SQRT_MAX)
        && ay > SLC_TYPE(1.2) * SLC_TYPE(SLC_SQRT_MIN)) {
        slc_type val = y * exp(x);
        slc_type err = compute_err
            ? (SLC_TYPE(2.0) + FABS(x)) * EPS * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    slc_type ly  = log(ay);
    slc_type lnr = x + ly;

    if (lnr > SLC_TYPE(SLC_LOG_MAX) - SLC_TYPE(0.01))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    /* Divergence: GSL returns UNDERFLOW_ERROR; SLC returns 0 silently */
    if (lnr < SLC_TYPE(SLC_LOG_MIN) + SLC_TYPE(0.01))
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));

    slc_type sy   = SLC_TYPE(SLC_SIGN(y));
    slc_type M    = floor(x);
    slc_type N    = floor(ly);
    slc_type a    = x  - M;
    slc_type b    = ly - N;
    slc_type berr = compute_err
        ? SLC_TYPE(2.0) * EPS * (FABS(ly) + FABS(N))
        : SLC_TYPE(0.0);
    slc_type val  = sy * exp(M + N) * exp(a + b);
    slc_type err  = compute_err
        ? (berr + SLC_TYPE(2.0) * EPS * (M + N + SLC_TYPE(1.0))) * FABS(val)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_exp_mult(slc_type x, slc_type y) { return slc_sf_exp_mult_r(false, x, y).x; }

/* -------------------------------------------------------------------------
 * slc_sf_expm1 -- GSL algorithm port (gsl_sf_exp.c : gsl_sf_expm1_e)
 *
 * Two branches on |x|:
 *   |x| < M_LN2  : 12-term Horner expansion of e^x-1 = x + x^2/2! + ...
 *   |x| >= M_LN2 : exp(x)-1 directly (cancellation not significant here)
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_expm1_gsl(slc_type x) {
    if (FABS(x) < SLC_TYPE(M_LN2)) {
        return x * (SLC_TYPE(1.0) + x * (            // 1/1!
                    SLC_TYPE(1.0/2.0) + x * (        // 1/2!
                    SLC_TYPE(1.0/6.0) + x * (        // 1/3!
                    SLC_TYPE(1.0/24.0) + x * (       // 1/4!
                    SLC_TYPE(1.0/120.0) + x * (      // 1/5!
                    SLC_TYPE(1.0/720.0) + x * (      // 1/6!
                    SLC_TYPE(1.0/5040.0) + x * (     // 1/7!
                    SLC_TYPE(1.0/40320.0) + x * (    // 1/8!
                    SLC_TYPE(1.0/362880.0) + x * (   // 1/9!
                    SLC_TYPE(1.0/3628800.0) + x * (  // 1/10!
                    SLC_TYPE(1.0/39916800.0) + x *   // 1/11!
                    SLC_TYPE(1.0/479001600.0)))))))))))  // 1/12!
        );
    }
    return exp(x) - SLC_TYPE(1.0);
}


/* -------------------------------------------------------------------------
 * slc_sf_exprel -- GPU version
 * No native exprel built-in; uses hardware exp().  Loses precision for
 * small |x| where exp(x)-1 cancels; guarded at |x| < SLC_EPSILON.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_exprel_gpu(slc_type x) {
    if (FABS(x) < SLC_TYPE(SLC_EPSILON)) return SLC_TYPE(1.0);
    return (exp(x) - SLC_TYPE(1.0)) / x;
}


/* -------------------------------------------------------------------------
 * slc_sf_exprel -- GSL algorithm port (gsl_sf_exp.c : gsl_sf_exprel_e)
 *
 * exprel(x) = expm1(x)/x; delegates to slc_sf_expm1_gsl which already
 * handles the small-|x| Taylor expansion accurately.  x=0 → limit 1.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_exprel_gsl(slc_type x) {
    if (FABS(x) < SLC_TYPE(SLC_EPSILON)) return SLC_TYPE(1.0);
    return slc_sf_expm1_gsl(x) / x;
}


/* -------------------------------------------------------------------------
 * slc_sf_exprel_2 -- GPU version
 * No native exprel_2 built-in; uses hardware exp().  Loses precision for
 * small |x| where exp(x)-1-x cancels; guarded at |x| < SLC_EPSILON.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_exprel_2_gpu(slc_type x) {
    if (FABS(x) < SLC_TYPE(SLC_EPSILON)) return SLC_TYPE(1.0);
    return SLC_TYPE(2.0) * (exp(x) - SLC_TYPE(1.0) - x) / (x * x);
}


/* -------------------------------------------------------------------------
 * slc_sf_exprel_2 -- GSL algorithm port (gsl_sf_exp.c : gsl_sf_exprel_2_e)
 *
 * exprel_2(x) = 2(e^x - 1 - x) / x^2 = 1 + x/3 + x^2/12 + ...
 * Two branches on |x|:
 *   |x| < M_LN2  : 11-term Horner expansion; coefficients 2/(j+2)!
 *   |x| >= M_LN2 : 2*(expm1_gsl(x) - x) / x^2 (cancellation not severe)
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_exprel_2_gsl(slc_type x) {
    if (FABS(x) < SLC_TYPE(M_LN2)) {
        return SLC_TYPE(1.0) + x * (                  // 2/2!
               SLC_TYPE(1.0/3.0) + x * (              // 2/3!
               SLC_TYPE(1.0/12.0) + x * (             // 2/4!
               SLC_TYPE(1.0/60.0) + x * (             // 2/5!
               SLC_TYPE(1.0/360.0) + x * (            // 2/6!
               SLC_TYPE(1.0/2520.0) + x * (           // 2/7!
               SLC_TYPE(1.0/20160.0) + x * (          // 2/8!
               SLC_TYPE(1.0/181440.0) + x * (         // 2/9!
               SLC_TYPE(1.0/1814400.0) + x * (        // 2/10!
               SLC_TYPE(1.0/19958400.0) + x *         // 2/11!
               SLC_TYPE(1.0/239500800.0))))))))));
    }
    return SLC_TYPE(2.0) * (slc_sf_expm1_gsl(x) - x) / (x * x);
}


/* =========================================================================
 * Implementation selectors
 * gpu=true or <FUNC>_USE_GPU_IMPL=true: use hardware built-in.
 * gpu=false and <FUNC>_USE_GPU_IMPL=false: use GSL algorithm port.
 * ========================================================================= */

DEVICE_FUNC slc_type slc_sf_exp(slc_type x) {
    return exp(x);
}

DEVICE_FUNC slc_type slc_sf_expm1(bool gpu, slc_type x) {
    if (SLC_SF_EXPM1_USE_GPU_IMPL || gpu) {
#if USL_OPENCL
        return expm1(x);
#else
        return exp(x) - SLC_TYPE(1.0);
#endif
    }
    return slc_sf_expm1_gsl(x);
}

DEVICE_FUNC slc_type slc_sf_exprel(bool gpu, slc_type x) {
    if (SLC_SF_EXPREL_USE_GPU_IMPL || gpu) return slc_sf_exprel_gpu(x);
    return slc_sf_exprel_gsl(x);
}

DEVICE_FUNC slc_type slc_sf_exprel_2(bool gpu, slc_type x) {
    if (SLC_SF_EXPREL_2_USE_GPU_IMPL || gpu) return slc_sf_exprel_2_gpu(x);
    return slc_sf_exprel_2_gsl(x);
}

/* -------------------------------------------------------------------------
 * slc_exprel_n_CF -- Lentz continued fraction for exprel_n
 *
 * Private helper used by slc_sf_exprel_n_r when -10N < x <= N.
 * GSL reference: gsl/specfunc/exp.c : exprel_n_CF (static)
 *
 * Continued fraction representation of exprel_n(x) converges for
 * |x| not too large relative to N.  Up to 5000 Lentz steps.
 * Error: 4*(n+1)*epsilon*|fn|.
 *
 * Dependencies: SLC_IS_ODD, SLC_SQRT_MAX, SLC_EPSILON, FABS,
 *               SLC_TYPE, SLC_RESULT, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_exprel_n_CF(bool compute_err, slc_type N, slc_type x)
{
    const slc_type RECUR_BIG = SLC_TYPE(SLC_SQRT_MAX);
    const int maxiter = 5000;

    int n = 1;
    slc_type Anm2 = SLC_TYPE(1.0);
    slc_type Bnm2 = SLC_TYPE(0.0);
    slc_type Anm1 = SLC_TYPE(0.0);
    slc_type Bnm1 = SLC_TYPE(1.0);
    slc_type a1   = SLC_TYPE(1.0);
    slc_type b1   = SLC_TYPE(1.0);
    slc_type a2   = -x;
    slc_type b2   = N + SLC_TYPE(1.0);

    slc_type An = b1*Anm1 + a1*Anm2;   /* A1 */
    slc_type Bn = b1*Bnm1 + a1*Bnm2;   /* B1 */

    /* one explicit step before the main pattern */
    n++;
    Anm2 = Anm1; Bnm2 = Bnm1;
    Anm1 = An;   Bnm1 = Bn;
    An = b2*Anm1 + a2*Anm2;            /* A2 */
    Bn = b2*Bnm1 + a2*Bnm2;            /* B2 */

    slc_type fn = An / Bn;

    while (n < maxiter) {
        slc_type an, bn, old_fn, del;
        n++;
        Anm2 = Anm1; Bnm2 = Bnm1;
        Anm1 = An;   Bnm1 = Bn;
        an = SLC_IS_ODD(n) ? SLC_TYPE((n-1)/2) * x
                           : -(N + SLC_TYPE(n/2) - SLC_TYPE(1.0)) * x;
        bn = N + SLC_TYPE(n) - SLC_TYPE(1.0);
        An = bn*Anm1 + an*Anm2;
        Bn = bn*Bnm1 + an*Bnm2;

        if (FABS(An) > RECUR_BIG || FABS(Bn) > RECUR_BIG) {
            An   /= RECUR_BIG; Bn   /= RECUR_BIG;
            Anm1 /= RECUR_BIG; Bnm1 /= RECUR_BIG;
            Anm2 /= RECUR_BIG; Bnm2 /= RECUR_BIG;
        }

        old_fn = fn;
        fn     = An / Bn;
        del    = old_fn / fn;

        if (FABS(del - SLC_TYPE(1.0)) < SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON)) break;
    }

    slc_type err = compute_err
        ? SLC_TYPE(4.0) * SLC_TYPE(n + 1) * SLC_TYPE(SLC_EPSILON) * FABS(fn)
        : SLC_TYPE(0.0);
    return SLC_RESULT(fn, err);
}

/* -------------------------------------------------------------------------
 * slc_sf_exprel_n_r -- n-th order relative exponential with error estimate
 *
 * GSL reference: gsl/specfunc/exp.c : gsl_sf_exprel_n_e
 *
 * Branches on (N, x):
 *   N < 0              : NAN (domain error)
 *   x == 0             : 1.0
 *   |x| < ROOT3_EPS*N  : 1 + x/(N+1)*(1 + x/(N+2))   [quadratic approx]
 *   N == 0             : slc_sf_exp(x)
 *   N == 1             : slc_sf_exprel(false, x)
 *   N == 2             : slc_sf_exprel_2(false, x)
 *   x > N (big)        : e^(x + lnN! - N*ln(x))       [large-x asymptotic]
 *   x > N (Gamma term) : asymptotic with incomplete-Gamma ratio
 *   -10N < x <= N      : slc_exprel_n_CF (continued fraction)
 *   x <= -10N          : -N/x * sum_{k=0}^{N-1} prod_{j<k}(N-j)/x  [neg-inf asymptotic]
 *
 * Dependencies: slc_sf_exp, slc_sf_exprel, slc_sf_exprel_2, slc_sf_lnfact_r,
 *               slc_exprel_n_CF, SLC_ROOT3_EPSILON, SLC_LOG_EPSILON,
 *               SLC_LOG_MAX, SLC_EPSILON, FABS, log, exp,
 *               SLC_IS_ODD, SLC_TYPE, SLC_RESULT, INT, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_exprel_n_r(bool compute_err, int n, slc_type x)
{
    if (n < 0)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    if (x == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));

    /* quadratic approximation; never triggers for n==0 since ROOT3_EPS*0 == 0 */
    if (FABS(x) < SLC_TYPE(SLC_ROOT3_EPSILON) * SLC_TYPE(n)) {
        slc_type val = SLC_TYPE(1.0) + x / SLC_TYPE(n + 1) * (SLC_TYPE(1.0) + x / SLC_TYPE(n + 2));
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* low-order dispatch; Divergence: error estimate uses 2*eps*|val| rather than
     * delegating to exprel/_2 internal estimates (no _r variants available) */
    if (n == 0) {
        slc_type val = slc_sf_exp(x);
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    if (n == 1) {
        slc_type val = slc_sf_exprel(false, x);
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    if (n == 2) {
        slc_type val = slc_sf_exprel_2(false, x);
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* n >= 3 */
    slc_type N   = SLC_TYPE(n);
    slc_type EPS = SLC_TYPE(SLC_EPSILON);

    if (x > N) {
        slc_type ln_x    = log(x);
        slc_result lnf_N = slc_sf_lnfact_r(compute_err, uint(n));  /* log(n!) */
        slc_type lnterm  = N * ln_x;

        if (-x + N * (SLC_TYPE(1.0) + log(x / N)) < SLC_TYPE(SLC_LOG_EPSILON)) {
            /* Polynomial part negligible; exprel_n ≈ e^x * n! / x^n.
             * Inline gsl_sf_exp_err_e for the final exponentiation. */
            slc_type lnr_val = x + lnf_N.x - lnterm;
            slc_type lnr_err = compute_err
                ? EPS * (FABS(x) + FABS(lnf_N.x) + FABS(lnterm)) + lnf_N.y
                : SLC_TYPE(0.0);
            if (lnr_val > SLC_TYPE(SLC_LOG_MAX) - SLC_TYPE(5.0))
                return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
            slc_type val     = exp(lnr_val);
            slc_type exp_err = exp(FABS(lnr_err));
            slc_type err     = compute_err
                ? val * max(EPS, exp_err - SLC_TYPE(1.0) / exp_err) + SLC_TYPE(2.0)*EPS*FABS(val)
                : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        }
        else {
            /* Gamma-ratio identity: exprel_n = e^(x+lnN!-N*ln(x)) * (1 - Gamma[n,x]/Gamma[n])
             * with Gamma[n,x] ~ x^(n-1)*e^(-x)*bigGsum expanded asymptotically.
             * Inline gsl_sf_exp_err_e (pre) and gsl_sf_exp_mult_e (bigG_ratio). */
            slc_type lg_N      = lnf_N.x - log(N);     /* log(Gamma(n)) = log(n!) - log(n) */
            slc_type lnpre_val = x + lnf_N.x - lnterm;
            slc_type lnpre_err = compute_err
                ? EPS * (FABS(x) + FABS(lnf_N.x) + FABS(lnterm)) + lnf_N.y
                : SLC_TYPE(0.0);
            if (lnpre_val >= SLC_TYPE(SLC_LOG_MAX) - SLC_TYPE(5.0))
                return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

            slc_type pre_val = exp(lnpre_val);
            slc_type pre_edx = exp(FABS(lnpre_err));
            slc_type pre_err = compute_err
                ? pre_val * max(EPS, pre_edx - SLC_TYPE(1.0)/pre_edx) + SLC_TYPE(2.0)*EPS*FABS(pre_val)
                : SLC_TYPE(0.0);

            slc_type ln_bigG_pre = -x + SLC_TYPE(n - 1) * ln_x - lg_N;
            slc_type bigGsum = SLC_TYPE(1.0);
            slc_type term    = SLC_TYPE(1.0);
            for (int k = 1; k < n; k++) {
                term    *= SLC_TYPE(n - k) / x;
                bigGsum += term;
            }
            /* Divergence: GSL returns val=0,err=0 on exp_mult overflow; SLC returns NAN */
            if (ln_bigG_pre + log(FABS(bigGsum) + SLC_TYPE(1.0)) > SLC_TYPE(SLC_LOG_MAX))
                return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
            slc_type bigG_val = exp(ln_bigG_pre) * bigGsum;
            slc_type bigG_err = compute_err ? SLC_TYPE(2.0)*EPS*FABS(bigG_val) : SLC_TYPE(0.0);

            slc_type val = pre_val * (SLC_TYPE(1.0) - bigG_val);
            slc_type err = compute_err
                ? pre_val  * (SLC_TYPE(2.0)*EPS + bigG_err)
                  + pre_err * FABS(SLC_TYPE(1.0) - bigG_val)
                  + SLC_TYPE(2.0)*EPS*FABS(val)
                : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        }
    }
    else if (x > SLC_TYPE(-10.0) * N) {
        return slc_exprel_n_CF(compute_err, N, x);
    }
    else {
        /* x → −∞: exprel_n ≈ −n/x * (1 + (n−1)/x + (n−1)(n−2)/x² + ⋯) */
        slc_type sum  = SLC_TYPE(1.0);
        slc_type term = SLC_TYPE(1.0);
        for (int k = 1; k < n; k++) {
            term *= SLC_TYPE(n - k) / x;
            sum  += term;
        }
        slc_type val = -N / x * sum;
        slc_type err = compute_err ? SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_type slc_sf_exprel_n(int n, slc_type x) { return slc_sf_exprel_n_r(false, n, x).x; }

#endif
