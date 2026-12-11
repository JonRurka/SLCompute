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

#endif
