#ifndef _SLC_SPECFUNC_LEGENDRE_INC_
#define _SLC_SPECFUNC_LEGENDRE_INC_

DEVICE_FUNC slc_result slc_sf_legendre_P1_r (bool compute_err, slc_type x) { return SLC_RESULT(x, SLC_TYPE(0.0)); }
DEVICE_FUNC slc_type   slc_sf_legendre_P1   (slc_type x)                   { return x; }

DEVICE_FUNC slc_result slc_sf_legendre_P2_r(bool compute_err, slc_type x)
{
    slc_type val = SLC_TYPE(0.5) * (SLC_TYPE(3.0)*x*x - SLC_TYPE(1.0));
    slc_type err = compute_err
                   ? SLC_TYPE(SLC_DBL_EPSILON) * (FABS(SLC_TYPE(3.0)*x*x) + SLC_TYPE(1.0))
                   : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_legendre_P2(slc_type x) { return slc_sf_legendre_P2_r(false, x).x; }

DEVICE_FUNC slc_result slc_sf_legendre_P3_r(bool compute_err, slc_type x)
{
    slc_type val = SLC_TYPE(0.5) * x * (SLC_TYPE(5.0)*x*x - SLC_TYPE(3.0));
    slc_type err = compute_err
                   ? SLC_TYPE(SLC_DBL_EPSILON) * (FABS(val) + SLC_TYPE(0.5)*FABS(x)*(FABS(SLC_TYPE(5.0)*x*x) + SLC_TYPE(3.0)))
                   : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_legendre_P3(slc_type x) { return slc_sf_legendre_P3_r(false, x).x; }

/* -------------------------------------------------------------------------
 * Q₀(x) = ½ log((1+x)/(1−x))  for |x| < 1,  ½ log((x+1)/(x−1)) for x > 1
 * Domain: x > −1, x ≠ 1
 *
 * Four branches (GSL gsl_sf_legendre_Q0_e):
 *   domain     (x ≤ −1 or x == 1)              → NaN
 *   small |x|  (x² < ROOT6_DBL_EPSILON, ~0.05) → Taylor: x·Σ x^{2k}/(2k+1)
 *   |x| < 1                                     → ½ log((1+x)/(1−x))
 *   1 < x < 10                                  → ½ log((x+1)/(x−1))
 *   x ≥ 10                                      → (1/x) Horner in y=1/x²
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_legendre_Q0_r(bool compute_err, slc_type x)
{
    if (x <= SLC_TYPE(-1.0) || x == SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type val, err;

    if (x*x < SLC_TYPE(SLC_ROOT6_DBL_EPSILON)) {
        slc_type y = x * x;
        val = x * (SLC_TYPE(1.0) + y*(SLC_TYPE(1.0/3.0) + y*(SLC_TYPE(1.0/5.0) + y*(SLC_TYPE(1.0/7.0) + y*(SLC_TYPE(1.0/9.0) + y*SLC_TYPE(1.0/11.0))))));
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(x) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(1.0)) {
        val = SLC_TYPE(0.5) * log((SLC_TYPE(1.0) + x) / (SLC_TYPE(1.0) - x));
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(10.0)) {
        val = SLC_TYPE(0.5) * log((x + SLC_TYPE(1.0)) / (x - SLC_TYPE(1.0)));
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        slc_type y = SLC_TYPE(1.0) / (x * x);
        val = (SLC_TYPE(1.0) / x) * (SLC_TYPE(1.0) + y*(SLC_TYPE(1.0/3.0) + y*(SLC_TYPE(1.0/5.0) + y*(SLC_TYPE(1.0/7.0) + y*(SLC_TYPE(1.0/9.0) + y*(SLC_TYPE(1.0/11.0) + y*(SLC_TYPE(1.0/13.0) + y*SLC_TYPE(1.0/15.0))))))));
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_legendre_Q0(slc_type x) { return slc_sf_legendre_Q0_r(false, x).x; }

/* -------------------------------------------------------------------------
 * Q₁(x) = x·Q₀(x) − 1
 * Domain: x > −1, x ≠ 1
 *
 * Four branches (GSL gsl_sf_legendre_Q1_e):
 *   domain     (x ≤ −1 or x == 1)              → NaN
 *   small |x|  (x² < ROOT6_DBL_EPSILON, ~0.05) → Taylor: x²·Σ x^{2k}/(2k+1) − 1
 *   |x| < 1                                     → ½x log((1+x)/(1−x)) − 1
 *   1 < x < 6                                   → ½x log((x+1)/(x−1)) − 1
 *   x ≥ 6                                       → (1/(3x²)) Horner in y=1/x²
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_legendre_Q1_r(bool compute_err, slc_type x)
{
    if (x <= SLC_TYPE(-1.0) || x == SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type val, err;

    if (x*x < SLC_TYPE(SLC_ROOT6_DBL_EPSILON)) {
        slc_type y = x * x;
        val = y * (SLC_TYPE(1.0) + y*(SLC_TYPE(1.0/3.0) + y*(SLC_TYPE(1.0/5.0) + y*(SLC_TYPE(1.0/7.0) + y*(SLC_TYPE(1.0/9.0) + y*SLC_TYPE(1.0/11.0)))))) - SLC_TYPE(1.0);
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(1.0)) {
        val = SLC_TYPE(0.5) * x * log((SLC_TYPE(1.0) + x) / (SLC_TYPE(1.0) - x)) - SLC_TYPE(1.0);
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(6.0)) {
        val = SLC_TYPE(0.5) * x * log((x + SLC_TYPE(1.0)) / (x - SLC_TYPE(1.0))) - SLC_TYPE(1.0);
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        slc_type y = SLC_TYPE(1.0) / (x * x);
        val = (SLC_TYPE(1.0) / (SLC_TYPE(3.0)*x*x)) * (SLC_TYPE(1.0) + y*(SLC_TYPE(3.0/5.0) + y*(SLC_TYPE(3.0/7.0) + y*(SLC_TYPE(3.0/9.0) + y*(SLC_TYPE(3.0/11.0) + y*(SLC_TYPE(3.0/13.0) + y*(SLC_TYPE(3.0/15.0) + y*(SLC_TYPE(3.0/17.0) + y*SLC_TYPE(3.0/19.0)))))))));
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_legendre_Q1(slc_type x) { return slc_sf_legendre_Q1_r(false, x).x; }

#endif
