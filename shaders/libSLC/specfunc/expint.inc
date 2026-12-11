#ifndef _SLC_SPECFUNC_EXPINT_INC_
#define _SLC_SPECFUNC_EXPINT_INC_

#ifndef SLC_SF_EXPINT_E1_USE_GPU_IMPL
#define SLC_SF_EXPINT_E1_USE_GPU_IMPL false
#endif

DEVICE_FUNC slc_result slc_sf_expint_E1_gsl(bool compute_err, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
}

DEVICE_FUNC slc_type slc_sf_expint_E1_gpu(slc_type x)
{
    return slc_sf_expint_E1_gsl(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_expint_E1_r(bool compute_err, slc_type x)
{
    if (SLC_SF_EXPINT_E1_USE_GPU_IMPL)
        return SLC_RESULT(slc_sf_expint_E1_gpu(x), SLC_TYPE(0.0));
    return slc_sf_expint_E1_gsl(compute_err, x);
}

DEVICE_FUNC slc_type slc_sf_expint_E1(slc_type x) { return slc_sf_expint_E1_r(false, x).x; }

#endif
