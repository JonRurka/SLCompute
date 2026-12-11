#ifndef _SLC_SPECFUNC_POW_INT_INC_
#define _SLC_SPECFUNC_POW_INT_INC_

#ifndef SLC_SF_POW_INT_USE_GPU_IMPL
#define SLC_SF_POW_INT_USE_GPU_IMPL false
#endif

DEVICE_FUNC slc_result slc_sf_pow_int_r(bool compute_err, slc_type x, int n)
{
    return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
}
DEVICE_FUNC slc_type slc_sf_pow_int(slc_type x, int n) { return slc_sf_pow_int_r(false, x, n).x; }

#endif
