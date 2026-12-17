#ifndef _SLC_SPECFUNC_MATHIEU_INC_
#define _SLC_SPECFUNC_MATHIEU_INC_

#ifndef SLC_SF_MATHIEU_A_USE_GPU_IMPL
#define SLC_SF_MATHIEU_A_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_MATHIEU_B_USE_GPU_IMPL
#define SLC_SF_MATHIEU_B_USE_GPU_IMPL false
#endif

/* -------------------------------------------------------------------------
 * ceer -- GSL port (mathieu_charv.c : ceer)
 *
 * Even continued-fraction residual for the a_n characteristic value when
 * order is even: f(aa) = term_down + term_up - aa, root sought at f=0.
 * Upward tail: nterms Steed steps from the top; downward: order/2-1 steps.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_ceer(int order, slc_type qq, slc_type aa, int nterms)
{
    return SLC_TYPE(0.0);
}

/* -------------------------------------------------------------------------
 * ceor -- GSL port (mathieu_charv.c : ceor)
 *
 * Odd continued-fraction residual for the a_n characteristic value when
 * order is odd: initial term = q, downward tail has (order/2 - 0.5) steps.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_ceor(int order, slc_type qq, slc_type aa, int nterms)
{
    return SLC_TYPE(0.0);
}

/* -------------------------------------------------------------------------
 * seer -- GSL port (mathieu_charv.c : seer)
 *
 * Even continued-fraction residual for the b_n characteristic value when
 * order is even: initial term = 0, downward tail has order/2-1 steps.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_seer(int order, slc_type qq, slc_type aa, int nterms)
{
    return SLC_TYPE(0.0);
}

/* -------------------------------------------------------------------------
 * seor -- GSL port (mathieu_charv.c : seor)
 *
 * Odd continued-fraction residual for the b_n characteristic value when
 * order is odd: initial term = -q, downward tail has (order/2 - 0.5) steps.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_seor(int order, slc_type qq, slc_type aa, int nterms)
{
    return SLC_TYPE(0.0);
}

/* -------------------------------------------------------------------------
 * slc_mathieu_asymptotic -- GSL port (mathieu_charv.c : asymptotic)
 *
 * 6th-order asymptotic expansion for the characteristic value at large q.
 * Alhargan (2000) Eq. 38, p. 397; uses only sqrt.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_asymptotic(int order, slc_type qq)
{
    return SLC_TYPE(0.0);
}

/* -------------------------------------------------------------------------
 * slc_mathieu_solve_cubic -- GSL port (mathieu_charv.c : solve_cubic)
 *
 * Real root of x³ + c2·x² + c1·x + c0 = 0 via Cardano / trigonometric
 * method. Uses sqrt, pow (cube root), acos, cos, FABS.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_solve_cubic(slc_type c2, slc_type c1, slc_type c0)
{
    return SLC_TYPE(0.0);
}

/* -------------------------------------------------------------------------
 * slc_mathieu_approx_c -- GSL port (mathieu_charv.c : approx_c)
 *
 * Initial approximation for the even characteristic value a_n(q).
 * Orders 0-3: closed-form formulas (Alhargan Eqs. 31-34) or cubic.
 * Orders 4-69: Eq. 30 perturbation series, blended with asymptotic.
 * Orders ≥70: n².
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_approx_c(int order, slc_type qq)
{
    return SLC_TYPE(0.0);
}

/* -------------------------------------------------------------------------
 * slc_mathieu_approx_s -- GSL port (mathieu_charv.c : approx_s)
 *
 * Initial approximation for the odd characteristic value b_n(q).
 * Orders 1-3: closed-form formulas (Alhargan Eqs. 35-37) or cubic.
 * Orders 4-69: Eq. 30 perturbation series, blended with asymptotic.
 * Orders ≥70: n².
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_approx_s(int order, slc_type qq)
{
    return SLC_TYPE(0.0);
}

/* -------------------------------------------------------------------------
 * slc_mathieu_charv_r -- shared driver for a_r and b_r
 *
 * Avoids mutual recursion (illegal in GLSL/HLSL/OpenCL) by normalising
 * the negative-q symmetry A&S 20.8.3 into input parameters before the
 * secant loop:
 *   even n: a_n(-q) = a_n(q),  b_n(-q) = b_n(q)   → flip sign of q only
 *   odd  n: a_n(-q) = b_n(q),  b_n(-q) = a_n(q)   → flip sign of q + swap type
 *
 * is_even_type=true  → computing a_n (uses ceer/ceor, approx_c)
 * is_even_type=false → computing b_n (uses seer/seor, approx_s)
 *
 * Outer retry loop bounded to 1000 iterations; inner secant loop bounded
 * to 41 iterations; CF tail bounded to 50 terms.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_mathieu_charv_r(bool compute_err, bool is_even_type,
                                           int order, slc_type q)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
}

DEVICE_FUNC slc_result slc_sf_mathieu_a_r(bool compute_err, int order, slc_type q)
{
    return slc_mathieu_charv_r(compute_err, true, order, q);
}

DEVICE_FUNC slc_type slc_sf_mathieu_a(int order, slc_type q)
{
    return slc_sf_mathieu_a_r(false, order, q).x;
}

DEVICE_FUNC slc_result slc_sf_mathieu_b_r(bool compute_err, int order, slc_type q)
{
    return slc_mathieu_charv_r(compute_err, false, order, q);
}

DEVICE_FUNC slc_type slc_sf_mathieu_b(int order, slc_type q)
{
    return slc_sf_mathieu_b_r(false, order, q).x;
}

#endif
