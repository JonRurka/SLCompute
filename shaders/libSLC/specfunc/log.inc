#ifndef _SLC_SPECFUNC_LOG_INC_
#define _SLC_SPECFUNC_LOG_INC_

#ifndef SLC_SF_LOG_1PLUSX_USE_GPU_IMPL
#define SLC_SF_LOG_1PLUSX_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_LOG_1PLUSX_MX_USE_GPU_IMPL
#define SLC_SF_LOG_1PLUSX_MX_USE_GPU_IMPL false
#endif



/* -------------------------------------------------------------------------
 * slc_sf_log_1plusx -- GPU version
 * OpenCL provides log1p() natively; other platforms fall back to log(1+x)
 * which loses precision for small |x| (cancellation in 1+x).
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_log_1plusx_gpu(slc_type x) {
    if (x <= SLC_TYPE(-1.0)) return SLC_TYPE(SLC_NAN);
#if USL_OPENCL
    return log1p(x);
#else
    return log(SLC_TYPE(1.0) + x);
#endif
}


/* -------------------------------------------------------------------------
 * slc_sf_log_1plusx -- GSL algorithm port (gsl_sf_log.c : gsl_sf_log_1plusx_e)
 *
 * log(1+x) = x - x^2/2 + x^3/3 - ... accurate to machine epsilon for
 * |x| < 0.01 via 10-term Horner; direct log(1+x) otherwise (cancellation
 * is not significant for larger |x|).  Domain: x > -1.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_log_1plusx_gsl(slc_type x) {
    if (x <= SLC_TYPE(-1.0)) return SLC_TYPE(SLC_NAN);
    if (FABS(x) < SLC_TYPE(0.01)) {
        return x * (SLC_TYPE(1.0) + x * (          // 1/1
               SLC_TYPE(-1.0/2.0) + x * (           // 1/2
               SLC_TYPE( 1.0/3.0) + x * (           // 1/3
               SLC_TYPE(-1.0/4.0) + x * (           // 1/4
               SLC_TYPE( 1.0/5.0) + x * (           // 1/5
               SLC_TYPE(-1.0/6.0) + x * (           // 1/6
               SLC_TYPE( 1.0/7.0) + x * (           // 1/7
               SLC_TYPE(-1.0/8.0) + x * (           // 1/8
               SLC_TYPE( 1.0/9.0) + x *             // 1/9
               SLC_TYPE(-1.0/10.0))))))))));         // 1/10
    }
    return log(SLC_TYPE(1.0) + x);
}


/* -------------------------------------------------------------------------
 * slc_sf_log_1plusx_mx -- GPU version
 * No native built-in; uses hardware log(). Loses precision for small |x|
 * where log(1+x) ≈ x and catastrophic cancellation occurs on subtraction.
 * OpenCL uses log1p(x) which is marginally more accurate.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_log_1plusx_mx_gpu(slc_type x) {
    if (x <= SLC_TYPE(-1.0)) return SLC_TYPE(SLC_NAN);
#if USL_OPENCL
    return log1p(x) - x;
#else
    return log(SLC_TYPE(1.0) + x) - x;
#endif
}


/* -------------------------------------------------------------------------
 * slc_sf_log_1plusx_mx -- GSL algorithm port (gsl_sf_log.c : gsl_sf_log_1plusx_mx_e)
 *
 * log(1+x) - x = -x^2/2 + x^3/3 - x^4/4 + ...
 * Factor x^2: x^2 * (-1/2 + x*(1/3 + x*(-1/4 + ...)))
 * 9-coefficient Horner for |x| < 0.01; direct log(1+x)-x otherwise.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_log_1plusx_mx_gsl(slc_type x) {
    if (x <= SLC_TYPE(-1.0)) return SLC_TYPE(SLC_NAN);
    if (FABS(x) < SLC_TYPE(0.01)) {
        return x * x * (SLC_TYPE(-1.0/2.0) + x * (      // -1/2
                        SLC_TYPE( 1.0/3.0) + x * (       //  1/3
                        SLC_TYPE(-1.0/4.0) + x * (       // -1/4
                        SLC_TYPE( 1.0/5.0) + x * (       //  1/5
                        SLC_TYPE(-1.0/6.0) + x * (       // -1/6
                        SLC_TYPE( 1.0/7.0) + x * (       //  1/7
                        SLC_TYPE(-1.0/8.0) + x * (       // -1/8
                        SLC_TYPE( 1.0/9.0) + x *         //  1/9
                        SLC_TYPE(-1.0/10.0)))))))));      // -1/10
    }
    return log(SLC_TYPE(1.0) + x) - x;
}


/* =========================================================================
 * Implementation selectors
 * ========================================================================= */

DEVICE_FUNC slc_result slc_sf_log_r(bool compute_err, slc_type x) {
    if (x <= SLC_TYPE(0.0)) return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_type val = log(x);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_log(slc_type x) { return slc_sf_log_r(false, x).x; }

DEVICE_FUNC slc_result slc_sf_log_abs_r(bool compute_err, slc_type x) {
    if (x == SLC_TYPE(0.0)) return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_type val = log(FABS(x));
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_log_abs(slc_type x) { return slc_sf_log_abs_r(false, x).x; }

DEVICE_FUNC slc_type slc_sf_log_1plusx(bool gpu, slc_type x) {
    if (SLC_SF_LOG_1PLUSX_USE_GPU_IMPL || gpu) return slc_sf_log_1plusx_gpu(x);
    return slc_sf_log_1plusx_gsl(x);
}

DEVICE_FUNC slc_type slc_sf_log_1plusx_mx(bool gpu, slc_type x) {
    if (SLC_SF_LOG_1PLUSX_MX_USE_GPU_IMPL || gpu) return slc_sf_log_1plusx_mx_gpu(x);
    return slc_sf_log_1plusx_mx_gsl(x);
}


/* =========================================================================
 * Complex logarithm  log(zr + i·zi) → (ln|z|, arg(z))
 * GSL: gsl_sf_complex_log_e (gsl_sf_log.h:62, log.c:142)
 * ========================================================================= */

#ifndef SLC_SF_COMPLEX_LOG_USE_GPU_IMPL
#define SLC_SF_COMPLEX_LOG_USE_GPU_IMPL false
#endif

DEVICE_FUNC slc_vec2_result slc_sf_complex_log_gpu(slc_type zr, slc_type zi)
{
    slc_type lnr   = SLC_TYPE(0.5) * log(zr*zr + zi*zi);
    slc_type theta = atan2(zi, zr);
    return slc_vec2_result(slc_vec2_type(lnr, theta), slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
}

DEVICE_FUNC slc_vec2_result slc_sf_complex_log_gsl(bool compute_err, slc_type zr, slc_type zi)
{
    if (zr == SLC_TYPE(0.0) && zi == SLC_TYPE(0.0))
        return slc_vec2_result(slc_vec2_type(SLC_NAN, SLC_NAN), slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
    slc_type ax  = FABS(zr);
    slc_type ay  = FABS(zi);
    slc_type mn  = min(ax, ay);
    slc_type mx  = max(ax, ay);
    slc_type lnr = log(mx) + SLC_TYPE(0.5) * log(SLC_TYPE(1.0) + (mn/mx)*(mn/mx));
    slc_type th  = atan2(zi, zr);
    slc_vec2_type val = slc_vec2_type(lnr, th);
    /* theta error is bounded by eps*|lnr|, not eps*|theta| — GSL convention */
    slc_vec2_type err = compute_err
                        ? slc_vec2_type(SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(lnr),
                                        SLC_TYPE(SLC_EPSILON) * FABS(lnr))
                        : slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0));
    return slc_vec2_result(val, err);
}

DEVICE_FUNC slc_vec2_result slc_sf_complex_log_r(bool compute_err, bool gpu, slc_type zr, slc_type zi)
{
    if (SLC_SF_COMPLEX_LOG_USE_GPU_IMPL || gpu) return slc_sf_complex_log_gpu(zr, zi);
    return slc_sf_complex_log_gsl(compute_err, zr, zi);
}
DEVICE_FUNC slc_vec2_type slc_sf_complex_log(bool gpu, slc_type zr, slc_type zi) { return slc_sf_complex_log_r(false, gpu, zr, zi).val; }

#endif
