#ifndef _SLC_SPECFUNC_POW_INT_INC_
#define _SLC_SPECFUNC_POW_INT_INC_

/* =========================================================================
 * Section 1 — selector macros
 * ========================================================================= */

#ifndef SLC_SF_POW_INT_USE_GPU_IMPL
#define SLC_SF_POW_INT_USE_GPU_IMPL false
#endif

/* =========================================================================
 * Section 2 — _gpu and _gsl implementations
 * ========================================================================= */

/* OpenCL path: pown() is an exact integer-power built-in; avoids the
 * log/exp rounding that pow(x, (float)n) would introduce.
 * Non-OpenCL path: replicate the GSL squaring loop without error tracking
 * since GLSL/HLSL/CUDA have no equivalent intrinsic.
 * GSL reference: gsl/specfunc/pow_int.c : gsl_sf_pow_int_e */
DEVICE_FUNC slc_type slc_sf_pow_int_gpu(slc_type x, int n)
{
#if USL_OPENCL
    return pown(x, n);
#else
    /* Divergence: non-OpenCL platforms have no integer-power intrinsic;
     * repeated squaring is used without error tracking. */
    if (n < 0) {
        if (x == SLC_TYPE(0.0)) return SLC_TYPE(SLC_NAN);
        x = SLC_TYPE(1.0) / x;
        n = -n;
    }
    slc_type val = SLC_TYPE(1.0);
    int ni = n;
    do {
        if (SLC_IS_ODD(ni)) val *= x;
        ni >>= 1;
        x *= x;
    } while (ni != 0);
    return val;
#endif
}

/* GSL reference: gsl/specfunc/pow_int.c : gsl_sf_pow_int_e
 * Repeated squaring, O(log n). Error estimate: 2·eps·(count+1)·|val|.
 * Divergence: GSL returns signed infinity + EOVRFLW for x==0, n<0;
 * SLC returns NAN (no error-code mechanism on GPU). */
DEVICE_FUNC slc_result slc_sf_pow_int_gsl(bool compute_err, slc_type x, int n)
{
    if (n < 0) {
        if (x == SLC_TYPE(0.0))
            return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
        x = SLC_TYPE(1.0) / x;
        n = -n;
    }

    slc_type val = SLC_TYPE(1.0);
    int count = 0;
    int ni = n;

    /* do-while handles n==0 correctly: returns 1.0 (0⁰ = 1, continuous in x) */
    do {
        if (SLC_IS_ODD(ni)) val *= x;
        ni >>= 1;
        x  *= x;
        count++;
    } while (ni != 0);

    slc_type err = compute_err
        ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * SLC_TYPE(count + 1) * FABS(val)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* =========================================================================
 * Section 3 — public selector functions
 * ========================================================================= */

DEVICE_FUNC slc_result slc_sf_pow_int_r(bool compute_err, slc_type x, int n)
{
    if (SLC_SF_POW_INT_USE_GPU_IMPL)
        return SLC_RESULT(slc_sf_pow_int_gpu(x, n), SLC_TYPE(0.0));
    return slc_sf_pow_int_gsl(compute_err, x, n);
}

DEVICE_FUNC slc_type slc_sf_pow_int(slc_type x, int n) { return slc_sf_pow_int_r(false, x, n).x; }

#endif
