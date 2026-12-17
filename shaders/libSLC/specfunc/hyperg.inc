#ifndef _SLC_HYPERG_INC_
#define _SLC_HYPERG_INC_

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_1F1_int_r -- Kummer confluent hypergeometric M(m; n; x)
 *                            with integer parameters m, n
 *
 * GSL reference: gsl/specfunc/hyperg_1F1.c : gsl_sf_hyperg_1F1_int_e
 *
 * M(m; n; x) = Σ_{k=0}^{∞} (m)_k xᵏ / ((n)_k k!)
 *
 * Dependencies: (not yet ported)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_1F1_int_r(bool compute_err, slc_int_type m, slc_int_type n, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}

DEVICE_FUNC slc_type slc_sf_hyperg_1F1_int(slc_int_type m, slc_int_type n, slc_type x)
{
    return slc_sf_hyperg_1F1_int_r(false, m, n, x).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_U_int_r -- Tricomi confluent hypergeometric U(m; n; x)
 *                          with integer parameters m, n
 *
 * GSL reference: gsl/specfunc/hyperg_U.c : gsl_sf_hyperg_U_int_e
 *
 * U(m; n; x) = 1/Γ(m) ∫₀^∞ e^(−xt) t^(m−1) (1+t)^(n−m−1) dt,  x > 0
 *
 * Dependencies: (not yet ported)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_U_int_r(bool compute_err, slc_int_type m, slc_int_type n, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}

DEVICE_FUNC slc_type slc_sf_hyperg_U_int(slc_int_type m, slc_int_type n, slc_type x)
{
    return slc_sf_hyperg_U_int_r(false, m, n, x).x;
}

#endif /* _SLC_HYPERG_INC_ */
