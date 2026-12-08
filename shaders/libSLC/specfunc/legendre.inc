#ifndef _SLC_SPECFUNC_LEGENDRE_INC_
#define _SLC_SPECFUNC_LEGENDRE_INC_

slc_result slc_sf_legendre_P1_r (bool compute_err, slc_type x) { return slc_result(x, SLC_TYPE(0.0)); }
slc_type   slc_sf_legendre_P1   (slc_type x)                   { return x; }

slc_result slc_sf_legendre_P2_r(bool compute_err, slc_type x)
{
    slc_type val = SLC_TYPE(0.5) * (SLC_TYPE(3.0)*x*x - SLC_TYPE(1.0));
    slc_type err = compute_err
                   ? SLC_TYPE(SLC_DBL_EPSILON) * (FABS(SLC_TYPE(3.0)*x*x) + SLC_TYPE(1.0))
                   : SLC_TYPE(0.0);
    return slc_result(val, err);
}

slc_type slc_sf_legendre_P2(slc_type x) { return slc_sf_legendre_P2_r(false, x).x; }

slc_result slc_sf_legendre_P3_r (bool compute_err, slc_type x) { return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0)); }
slc_type   slc_sf_legendre_P3   (slc_type x)                   { return slc_sf_legendre_P3_r(false, x).x; }

slc_result slc_sf_legendre_Q0_r (bool compute_err, slc_type x) { return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0)); }
slc_type   slc_sf_legendre_Q0   (slc_type x)                   { return slc_sf_legendre_Q0_r(false, x).x; }

slc_result slc_sf_legendre_Q1_r (bool compute_err, slc_type x) { return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0)); }
slc_type   slc_sf_legendre_Q1   (slc_type x)                   { return slc_sf_legendre_Q1_r(false, x).x; }

#endif
