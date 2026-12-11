#ifndef _SLC_SPECFUNC_CLAUSEN_INC_
#define _SLC_SPECFUNC_CLAUSEN_INC_

#ifndef CLAUSEN_ANGLE_RESTRICT_POS_USE_GPU_IMPL
#define CLAUSEN_ANGLE_RESTRICT_POS_USE_GPU_IMPL true
#endif

/* -------------------------------------------------------------------------
 * aclaus_cs: 15-term Chebyshev on t = 2x²/π²−1, x ∈ [0, π]
 * interval [-1, 1] → y = t, y2 = 2t (no rescaling since a=−1, b=1)
 * Clenshaw: d=dd=0, j=14..1: d=y2*d−dd+c[j], dd=prev_d
 * result = t*d − dd + 0.5*c[0]
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_cheb_eval_aclaus(bool compute_err, slc_type t)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * t;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.4e-18);                   dd = tmp; if (compute_err) e += FABS(d); /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.68e-17);                  dd = tmp; if (compute_err) e += FABS(d); /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1100e-15);                dd = tmp; if (compute_err) e += FABS(d); /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.18197e-14);               dd = tmp; if (compute_err) e += FABS(d); /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3058040e-13);             dd = tmp; if (compute_err) e += FABS(d); /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.52400462e-12);            dd = tmp; if (compute_err) e += FABS(d); /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.919659293e-11);           dd = tmp; if (compute_err) e += FABS(d); /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.16635723056e-09);         dd = tmp; if (compute_err) e += FABS(d); /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.313004135337e-08);        dd = tmp; if (compute_err) e += FABS(d); /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.6213240591653e-07);       dd = tmp; if (compute_err) e += FABS(d); /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.133315187571472e-05);     dd = tmp; if (compute_err) e += FABS(d); /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3245250328531645e-04);    dd = tmp; if (compute_err) e += FABS(d); /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.101642475021151164e-02);  dd = tmp; if (compute_err) e += FABS(d); /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.723324281221257925e-01);  dd = tmp; if (compute_err) e += FABS(d); /* j=1  */
    slc_type val = t * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.142694363766688447e+00); /* j=0  */
    if (compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(SLC_TYPE(0.4e-18)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * slc_sf_clausen_r -- GSL port (clausen.c : gsl_sf_clausen_e)
 *
 * Cl₂(x) = −∫₀ˣ log|2 sin(t/2)| dt,  odd function.
 *
 * Three branches after reduction to [0, π):
 *   x == 0                             → 0
 *   x < x_cut  (π·√ε ≈ 4.69e−8)       → x·(1 − log x),  first-order Taylor
 *   general                            → x·(C(t) − log x),  t = 2x²/π² − 1
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_clausen_r(bool compute_err, slc_type x)
{
    slc_type x_cut = SLC_TYPE(M_PI) * SLC_TYPE(SLC_SQRT_DBL_EPSILON);
    slc_type sgn   = x < SLC_TYPE(0.0) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);
    x = FABS(x);

    x = slc_sf_angle_restrict_pos(CLAUSEN_ANGLE_RESTRICT_POS_USE_GPU_IMPL, x);

    if (x > SLC_TYPE(M_PI)) {
        /* extra-precision fold: 2π = p0 + p1,  x → 2π − x */
        slc_type p0 = SLC_TYPE(6.28125);
        slc_type p1 = SLC_TYPE(0.19353071795864769253e-02);
        x   = (p0 - x) + p1;
        sgn = -sgn;
    }

    slc_type val, err;

    if (x == SLC_TYPE(0.0)) {
        val = SLC_TYPE(0.0);
        err = SLC_TYPE(0.0);
    } else if (x < x_cut) {
        val = x * (SLC_TYPE(1.0) - log(x));
        err = compute_err ? x * SLC_TYPE(SLC_DBL_EPSILON) : SLC_TYPE(0.0);
    } else {
        slc_type t    = SLC_TYPE(2.0) * (x*x / (SLC_TYPE(M_PI)*SLC_TYPE(M_PI)) - SLC_TYPE(0.5));
        slc_result cr = slc_cheb_eval_aclaus(compute_err, t);
        val = x * (cr.x - log(x));
        err = compute_err ? x * (cr.y + SLC_TYPE(SLC_DBL_EPSILON)) : SLC_TYPE(0.0);
    }

    return SLC_RESULT(sgn * val, err);
}
DEVICE_FUNC slc_type slc_sf_clausen(slc_type x) { return slc_sf_clausen_r(false, x).x; }

#endif
