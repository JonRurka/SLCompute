#ifndef _SLC_SPECFUNC_GEGENBAUER_INC_
#define _SLC_SPECFUNC_GEGENBAUER_INC_

/* -------------------------------------------------------------------------
 * slc_sf_gegenpoly_1_r -- C₁^λ(x) Gegenbauer (ultraspherical) polynomial
 *
 * GSL reference: gsl/specfunc/gegenbauer.c : gsl_sf_gegenpoly_1_e
 *
 * Algorithm (direct explicit representation):
 *   λ == 0  →  val = 2x,   err = 2ε|val|
 *   else    →  val = 2λx,  err = 4ε|val|
 *
 * Dependencies: FABS, SLC_TYPE, SLC_RESULT, SLC_EPSILON, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_gegenpoly_1_r(bool compute_err, slc_type lambda, slc_type x)
{
    slc_type val, err;
    if (lambda == SLC_TYPE(0.0)) {
        val = SLC_TYPE(2.0) * x;
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        val = SLC_TYPE(2.0) * lambda * x;
        err = compute_err ? SLC_TYPE(4.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_gegenpoly_1(slc_type lambda, slc_type x)
{
    return slc_sf_gegenpoly_1_r(false, lambda, x).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_gegenpoly_2_r -- C₂^λ(x) Gegenbauer polynomial
 *
 * GSL reference: gsl/specfunc/gegenbauer.c : gsl_sf_gegenpoly_2_e
 *
 * Algorithm (direct explicit representation):
 *   λ == 0  →  txx = 2x²
 *              val = −1 + txx
 *              err = 2ε|txx| + 2ε|val|
 *   else    →  val = λ(−1 + 2(1+λ)x²)
 *              err = ε(2|val| + |λ|)
 *
 * Dependencies: FABS, SLC_TYPE, SLC_RESULT, SLC_EPSILON, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_gegenpoly_2_r(bool compute_err, slc_type lambda, slc_type x)
{
    slc_type val, err;
    if (lambda == SLC_TYPE(0.0)) {
        slc_type txx = SLC_TYPE(2.0) * x * x;
        val = -SLC_TYPE(1.0) + txx;
        err = compute_err
            ? SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*FABS(txx)
              + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*FABS(val)
            : SLC_TYPE(0.0);
    } else {
        val = lambda * (-SLC_TYPE(1.0) + SLC_TYPE(2.0)*(SLC_TYPE(1.0)+lambda)*x*x);
        err = compute_err
            ? SLC_TYPE(SLC_EPSILON) * (SLC_TYPE(2.0)*FABS(val) + FABS(lambda))
            : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_gegenpoly_2(slc_type lambda, slc_type x)
{
    return slc_sf_gegenpoly_2_r(false, lambda, x).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_gegenpoly_3_r -- C₃^λ(x) Gegenbauer polynomial
 *
 * GSL reference: gsl/specfunc/gegenbauer.c : gsl_sf_gegenpoly_3_e
 *
 * Algorithm (direct explicit representation):
 *   c = 4 + λ(6 + 2λ)
 *   λ == 0  →  val = x(−2 + (4/3)x²)
 *              err = ε(2|val| + |x|)
 *   else    →  val = 2λx(−1 − λ + cx²/3)
 *              err = ε(2|val| + |λx|)
 *
 * Dependencies: FABS, SLC_TYPE, SLC_RESULT, SLC_EPSILON, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_gegenpoly_3_r(bool compute_err, slc_type lambda, slc_type x)
{
    slc_type val, err;
    if (lambda == SLC_TYPE(0.0)) {
        val = x * (-SLC_TYPE(2.0) + SLC_TYPE(4.0/3.0) * x * x);
        err = compute_err
            ? SLC_TYPE(SLC_EPSILON) * (SLC_TYPE(2.0)*FABS(val) + FABS(x))
            : SLC_TYPE(0.0);
    } else {
        slc_type c = SLC_TYPE(4.0) + lambda*(SLC_TYPE(6.0) + SLC_TYPE(2.0)*lambda);
        val = SLC_TYPE(2.0) * lambda * x * (-SLC_TYPE(1.0) - lambda + c*x*x/SLC_TYPE(3.0));
        err = compute_err
            ? SLC_TYPE(SLC_EPSILON) * (SLC_TYPE(2.0)*FABS(val) + FABS(lambda*x))
            : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_gegenpoly_3(slc_type lambda, slc_type x)
{
    return slc_sf_gegenpoly_3_r(false, lambda, x).x;
}

#endif
