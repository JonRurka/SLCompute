#ifndef _SLC_SPECFUNC_LAGUERRE_INC_
#define _SLC_SPECFUNC_LAGUERRE_INC_

/* -------------------------------------------------------------------------
 * slc_sf_laguerre_1_r -- L₁^a(x) = 1 + a − x
 *
 * GSL reference: gsl/specfunc/laguerre.c : gsl_sf_laguerre_1_e
 *
 * Algorithm (direct explicit representation):
 *   val = 1 + a − x
 *   err = 2ε(1 + |a| + |x|)
 *
 * No special cases. No external dependencies.
 * Dependencies: FABS, SLC_TYPE, SLC_RESULT, SLC_EPSILON, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_laguerre_1_r(bool compute_err, slc_type a, slc_type x)
{
    slc_type val = SLC_TYPE(1.0) + a - x;
    slc_type err = compute_err
                 ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * (SLC_TYPE(1.0) + FABS(a) + FABS(x))
                 : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_laguerre_1(slc_type a, slc_type x)
{
    return slc_sf_laguerre_1_r(false, a, x).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_laguerre_2_r -- L₂^a(x)
 *
 * GSL reference: gsl/specfunc/laguerre.c : gsl_sf_laguerre_2_e
 *
 * Algorithm (direct explicit representation):
 *   a == −2  →  val = ½x²,  err = 2ε|val|
 *   else     →  c0  = ½(2+a)(1+a)
 *               c1  = −(2+a)
 *               c2  = −½/(2+a)          [singularity at a=−2, handled above]
 *               val = c0 + c1·x·(1 + c2·x)
 *               err = 2ε(|c0| + 2|c1·x|·(1 + 2|c2·x|)) + 2ε|val|
 *
 * No external dependencies.
 * Dependencies: FABS, SLC_TYPE, SLC_RESULT, SLC_EPSILON, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_laguerre_2_r(bool compute_err, slc_type a, slc_type x)
{
    slc_type val, err;
    if (a == SLC_TYPE(-2.0)) {
        val = SLC_TYPE(0.5) * x * x;
        err = compute_err
            ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val)
            : SLC_TYPE(0.0);
    } else {
        slc_type c0 = SLC_TYPE(0.5) * (SLC_TYPE(2.0)+a) * (SLC_TYPE(1.0)+a);
        slc_type c1 = -(SLC_TYPE(2.0)+a);
        slc_type c2 = -SLC_TYPE(0.5) / (SLC_TYPE(2.0)+a);
        val = c0 + c1*x*(SLC_TYPE(1.0) + c2*x);
        err = compute_err
            ? SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)
              * (FABS(c0) + SLC_TYPE(2.0)*FABS(c1*x)*(SLC_TYPE(1.0) + SLC_TYPE(2.0)*FABS(c2*x)))
              + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*FABS(val)
            : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_laguerre_2(slc_type a, slc_type x)
{
    return slc_sf_laguerre_2_r(false, a, x).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_laguerre_3_r -- L₃^a(x)
 *
 * GSL reference: gsl/specfunc/laguerre.c : gsl_sf_laguerre_3_e
 *
 * Algorithm (direct explicit representation):
 *   a == −2  →  x2_6 = x²/6
 *               val  = x2_6·(3 − x)
 *               err  = x2_6·(3 + |x|)·2ε + 2ε|val|
 *   a == −3  →  val = −x²/6,  err = 2ε|val|
 *   else     →  c0  = (3+a)(2+a)(1+a)/6
 *               c1  = −c0·3/(1+a)        [= −(3+a)(2+a)/2; NaN when a=−1 since c0=0, 0/0]
 *               c2  = −1/(2+a)           [singularity at a=−2, handled above]
 *               c3  = −1/(3·(3+a))       [singularity at a=−3, handled above]
 *               val = c0 + c1·x·(1 + c2·x·(1 + c3·x))
 *               err = 2ε(|c0| + 2|c1·x|·(1 + 2|c2·x|·(1 + 2|c3·x|))) + 2ε|val|
 *
 * Note: a == −1 produces NaN via 0/0 in c1; GSL does not special-case it. SLC port diverges from GSL: same NaN behaviour preserved intentionally
 *
 * No external dependencies.
 * Dependencies: FABS, SLC_TYPE, SLC_RESULT, SLC_EPSILON, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_laguerre_3_r(bool compute_err, slc_type a, slc_type x)
{
    slc_type val, err;
    if (a == SLC_TYPE(-2.0)) {
        slc_type x2_6 = x * x / SLC_TYPE(6.0);
        val = x2_6 * (SLC_TYPE(3.0) - x);
        err = compute_err
            ? x2_6 * (SLC_TYPE(3.0) + FABS(x)) * SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON)
              + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val)
            : SLC_TYPE(0.0);
    } else if (a == SLC_TYPE(-3.0)) {
        val = -x * x / SLC_TYPE(6.0);
        err = compute_err
            ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val)
            : SLC_TYPE(0.0);
    } else {
        slc_type c0 = (SLC_TYPE(3.0)+a) * (SLC_TYPE(2.0)+a) * (SLC_TYPE(1.0)+a) / SLC_TYPE(6.0);
        slc_type c1 = -c0 * SLC_TYPE(3.0) / (SLC_TYPE(1.0)+a); /* 0/0 → NaN when a=−1; GSL matches */
        slc_type c2 = -SLC_TYPE(1.0) / (SLC_TYPE(2.0)+a);
        slc_type c3 = -SLC_TYPE(1.0) / (SLC_TYPE(3.0) * (SLC_TYPE(3.0)+a));
        val = c0 + c1*x*(SLC_TYPE(1.0) + c2*x*(SLC_TYPE(1.0) + c3*x));
        if (compute_err) {
            /* Bottom-up Horner error accumulation */
            err  = SLC_TYPE(1.0) + SLC_TYPE(2.0)*FABS(c3*x);
            err  = SLC_TYPE(1.0) + SLC_TYPE(2.0)*FABS(c2*x) * err;
            err  = SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON) * (FABS(c0) + SLC_TYPE(2.0)*FABS(c1*x) * err);
            err += SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON) * FABS(val);
        } else {
            err = SLC_TYPE(0.0);
        }
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_laguerre_3(slc_type a, slc_type x)
{
    return slc_sf_laguerre_3_r(false, a, x).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_laguerre_n_r -- Lₙ^a(x) generalized Laguerre polynomial, arbitrary n
 *
 * GSL reference: gsl/specfunc/laguerre.c : gsl_sf_laguerre_n_e
 *
 * Three-term recurrence: L₀^a=1, L₁^a=1+a−x,
 *   Lₙ^a = ((2n−1+a−x)·Lₙ₋₁^a − (n−1+a)·Lₙ₋₂^a) / n
 *
 * Dependencies: none beyond arithmetic
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_laguerre_n_r(bool compute_err, int n, slc_type a, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}
DEVICE_FUNC slc_type slc_sf_laguerre_n(int n, slc_type a, slc_type x) { return slc_sf_laguerre_n_r(false, n, a, x).x; }

#endif
