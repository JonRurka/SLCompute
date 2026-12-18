#ifndef _SLC_SPECFUNC_COULOMB_INC_
#define _SLC_SPECFUNC_COULOMB_INC_

#ifndef SLC_SF_HYDROGENICR_1_USE_GPU_IMPL
#define SLC_SF_HYDROGENICR_1_USE_GPU_IMPL false
#endif

DEVICE_FUNC slc_result slc_sf_hydrogenicR_1_r(bool compute_err, slc_type Z, slc_type r)
{
    if (Z <= SLC_TYPE(0.0) || r < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_type norm = SLC_TYPE(2.0) * Z * sqrt(Z);   // 2·Z^(3/2)
    slc_type val  = norm * exp(-Z * r);
    slc_type err  = compute_err
                    ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) * FABS(Z * r)
                    : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_hydrogenicR_1(slc_type Z, slc_type r) { return slc_sf_hydrogenicR_1_r(false, Z, r).x; }

#endif
