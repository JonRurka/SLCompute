#ifndef _SLC_SPECFUNC_SYNCHROTRON_INC_
#define _SLC_SPECFUNC_SYNCHROTRON_INC_

#ifndef SYNCHROTRON_POW_INT_USE_SLC_SF
#define SYNCHROTRON_POW_INT_USE_SLC_SF false
#endif

/* -------------------------------------------------------------------------
 * slc_cheb_eval_synchrotron1 -- GSL port (synchrotron.c : synchrotron1_cs)
 *
 * 13-term Chebyshev on t = x²/8 − 1, x ∈ (0, 4]; interval [−1, 1] → y = t.
 * Used in the mid-range branch of slc_sf_synchrotron_1_r.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_cheb_eval_synchrotron1(bool compute_err, slc_type t)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * t;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.15167e-15);              dd = tmp; if (compute_err) e += FABS(d); /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2086588e-13);            dd = tmp; if (compute_err) e += FABS(d); /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.240443082e-11);          dd = tmp; if (compute_err) e += FABS(d); /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.22815486544e-09);        dd = tmp; if (compute_err) e += FABS(d); /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.174638504670e-07);       dd = tmp; if (compute_err) e += FABS(d); /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.10512425288938e-05);     dd = tmp; if (compute_err) e += FABS(d); /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.481916772120371e-04);    dd = tmp; if (compute_err) e += FABS(d); /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.161362430201041242e-02); dd = tmp; if (compute_err) e += FABS(d); /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.372976075069301172e-01); dd = tmp; if (compute_err) e += FABS(d); /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.549281246730419979);     dd = tmp; if (compute_err) e += FABS(d); /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.560132133545072889);     dd = tmp; if (compute_err) e += FABS(d); /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(17.079395277408394574);     dd = tmp; if (compute_err) e += FABS(d); /* j=1  */
    slc_type val = t * d - dd + SLC_TYPE(0.5) * SLC_TYPE(30.364682982501076273); /* j=0 */
    if (compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(SLC_TYPE(0.15167e-15)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * slc_cheb_eval_synchrotron2 -- GSL port (synchrotron.c : synchrotron2_cs)
 *
 * 12-term Chebyshev on t = x²/8 − 1, x ∈ (0, 4]; interval [−1, 1] → y = t.
 * Used in the mid-range branch of slc_sf_synchrotron_1_r (paired with
 * slc_cheb_eval_synchrotron1) and in slc_sf_synchrotron_2_r.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_cheb_eval_synchrotron2(bool compute_err, slc_type t)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * t;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.5e-18);                  dd = tmp; if (compute_err) e += FABS(d); /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.77e-16);                 dd = tmp; if (compute_err) e += FABS(d); /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.10022e-13);              dd = tmp; if (compute_err) e += FABS(d); /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1079125e-11);            dd = tmp; if (compute_err) e += FABS(d); /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.949077166e-10);          dd = tmp; if (compute_err) e += FABS(d); /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.66634807498e-08);        dd = tmp; if (compute_err) e += FABS(d); /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3628633615300e-06);      dd = tmp; if (compute_err) e += FABS(d); /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.147609631270746e-04);    dd = tmp; if (compute_err) e += FABS(d); /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.4261716991089162e-03);   dd = tmp; if (compute_err) e += FABS(d); /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.81044573772151290e-02);  dd = tmp; if (compute_err) e += FABS(d); /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.898353677994187218e-01); dd = tmp; if (compute_err) e += FABS(d); /* j=1  */
    slc_type val = t * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.4490721623532660844); /* j=0 */
    if (compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(SLC_TYPE(0.5e-18)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * slc_cheb_eval_synchrotron1a -- GSL port (synchrotron.c : synchrotron1a_cs)
 *
 * 23-term Chebyshev on t = (12−x)/(x+4), x > 4; interval [−1, 1] → y = t.
 * Used in the large-x asymptotic branch of slc_sf_synchrotron_1_r.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_cheb_eval_synchrotron1a(bool compute_err, slc_type t)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * t;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.7e-18);                  dd = tmp; if (compute_err) e += FABS(d); /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.41e-17);                 dd = tmp; if (compute_err) e += FABS(d); /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.249e-16);                dd = tmp; if (compute_err) e += FABS(d); /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.152e-15);                dd = tmp; if (compute_err) e += FABS(d); /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.9291e-15);               dd = tmp; if (compute_err) e += FABS(d); /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.56994e-14);              dd = tmp; if (compute_err) e += FABS(d); /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.349967e-13);             dd = tmp; if (compute_err) e += FABS(d); /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2159150e-12);            dd = tmp; if (compute_err) e += FABS(d); /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.13352728e-11);           dd = tmp; if (compute_err) e += FABS(d); /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.83002988e-11);           dd = tmp; if (compute_err) e += FABS(d); /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.517914041e-10);          dd = tmp; if (compute_err) e += FABS(d); /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.325187537e-09);          dd = tmp; if (compute_err) e += FABS(d); /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2053099071e-08);         dd = tmp; if (compute_err) e += FABS(d); /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.13069882684e-07);        dd = tmp; if (compute_err) e += FABS(d); /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.838802856196e-07);       dd = tmp; if (compute_err) e += FABS(d); /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.5447747626984e-06);      dd = tmp; if (compute_err) e += FABS(d); /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.35827756389389e-05);     dd = tmp; if (compute_err) e += FABS(d); /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.240201021420640e-04);    dd = tmp; if (compute_err) e += FABS(d); /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1645105798619192e-03);   dd = tmp; if (compute_err) e += FABS(d); /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.11703826248775692e-02);  dd = tmp; if (compute_err) e += FABS(d); /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.86968099909964198e-02);  dd = tmp; if (compute_err) e += FABS(d); /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.741352864954200240e-01); dd = tmp; if (compute_err) e += FABS(d); /* j=1  */
    slc_type val = t * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.1329305161355000985); /* j=0 */
    if (compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(SLC_TYPE(0.7e-18)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_result slc_sf_synchrotron_1_r(bool compute_err, slc_type x)
{
    if (x < SLC_TYPE(0.0)) {
        /* domain error */
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(2.0) * SLC_TYPE(M_SQRT2) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
        /* near-zero Taylor: S1(x) ≈ 2.14952...·x^(1/3)·(1 − 0.84381...·x^(2/3)) */
        slc_type z   = pow(x, SLC_TYPE(1.0/3.0));
        slc_type cf  = SLC_TYPE(1.0) - SLC_TYPE(8.43812762813205e-01) * z * z;
        slc_type val = SLC_TYPE(2.14952824153447863671) * z * cf;
        slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else if (x <= SLC_TYPE(4.0)) {
        /* mid-range: two Chebyshev series on t = x²/8 − 1 */
        slc_type c0   = SLC_TYPE(M_PI) / SLC_TYPE(M_SQRT3);
        slc_type px   = pow(x, SLC_TYPE(1.0/3.0));
#if SYNCHROTRON_POW_INT_USE_SLC_SF
        slc_type px11 = slc_sf_pow_int(px, 11);
#else
        slc_type px11 = pow(x, SLC_TYPE(11.0/3.0));
#endif
        slc_type t    = x * x / SLC_TYPE(8.0) - SLC_TYPE(1.0);
        slc_result cr1 = slc_cheb_eval_synchrotron1(compute_err, t);
        slc_result cr2 = slc_cheb_eval_synchrotron2(compute_err, t);
        slc_type val = px * cr1.x - px11 * cr2.x - c0 * x;
        slc_type err = compute_err
            ? px * cr1.y + px11 * cr2.y + c0 * x * SLC_TYPE(SLC_DBL_EPSILON)
              + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else if (x < -SLC_TYPE(8.0) * SLC_TYPE(SLC_LOG_DBL_MIN) / SLC_TYPE(7.0)) {
        /* large-x asymptotic: √x · C1a(t) · exp(c0−x), t = (12−x)/(x+4) */
        slc_type c0  = SLC_TYPE(0.2257913526447274323630976); /* log(sqrt(π/2)) */
        slc_type t   = (SLC_TYPE(12.0) - x) / (x + SLC_TYPE(4.0));
        slc_result cr1 = slc_cheb_eval_synchrotron1a(compute_err, t);
        slc_type val = sqrt(x) * cr1.x * exp(c0 - x);
        slc_type err = compute_err
            ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) * (FABS(c0 - x) + SLC_TYPE(1.0))
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else {
        /* underflow: exp(c0 − x) flushes to zero */
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
}
DEVICE_FUNC slc_type slc_sf_synchrotron_1(slc_type x) { return slc_sf_synchrotron_1_r(false, x).x; }

/* -------------------------------------------------------------------------
 * slc_cheb_eval_synchrotron21 -- GSL port (synchrotron.c : synchrotron21_cs)
 *
 * 13-term Chebyshev on t = x²/8 − 1, x ∈ (0, 4]; interval [−1, 1] → y = t.
 * Used in the mid-range branch of slc_sf_synchrotron_2_r.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_cheb_eval_synchrotron21(bool compute_err, slc_type t)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * t;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.156e-15);                dd = tmp; if (compute_err) e += FABS(d); /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.21529e-13);              dd = tmp; if (compute_err) e += FABS(d); /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.24887296e-11);           dd = tmp; if (compute_err) e += FABS(d); /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2370769803e-09);         dd = tmp; if (compute_err) e += FABS(d); /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.18235530206e-07);        dd = tmp; if (compute_err) e += FABS(d); /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.110459595022e-05);       dd = tmp; if (compute_err) e += FABS(d); /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.51061258836577e-04);     dd = tmp; if (compute_err) e += FABS(d); /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.17296274552648414e-02);  dd = tmp; if (compute_err) e += FABS(d); /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.406688004668895584e-01); dd = tmp; if (compute_err) e += FABS(d); /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.6156793806995710776);    dd = tmp; if (compute_err) e += FABS(d); /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.3802499868335705968);    dd = tmp; if (compute_err) e += FABS(d); /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(23.037715594963734597);     dd = tmp; if (compute_err) e += FABS(d); /* j=1  */
    slc_type val = t * d - dd + SLC_TYPE(0.5) * SLC_TYPE(38.617839923843085480); /* j=0 */
    if (compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(SLC_TYPE(0.156e-15)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * slc_cheb_eval_synchrotron22 -- GSL port (synchrotron.c : synchrotron22_cs)
 *
 * 13-term Chebyshev on t = x²/8 − 1, x ∈ (0, 4]; interval [−1, 1] → y = t.
 * Used in the mid-range branch of slc_sf_synchrotron_2_r (paired with
 * slc_cheb_eval_synchrotron21).
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_cheb_eval_synchrotron22(bool compute_err, slc_type t)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * t;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.21e-17);                 dd = tmp; if (compute_err) e += FABS(d); /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3232e-15);               dd = tmp; if (compute_err) e += FABS(d); /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.420459e-13);             dd = tmp; if (compute_err) e += FABS(d); /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.45568444e-11);           dd = tmp; if (compute_err) e += FABS(d); /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.4041202360e-09);         dd = tmp; if (compute_err) e += FABS(d); /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.286865301123e-07);       dd = tmp; if (compute_err) e += FABS(d); /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.15857561349856e-05);     dd = tmp; if (compute_err) e += FABS(d); /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.659078932293042e-04);    dd = tmp; if (compute_err) e += FABS(d); /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.19661622334808802e-02);  dd = tmp; if (compute_err) e += FABS(d); /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.394816675827237234e-01); dd = tmp; if (compute_err) e += FABS(d); /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.4854879477453714538);    dd = tmp; if (compute_err) e += FABS(d); /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.1353463612853425684);    dd = tmp; if (compute_err) e += FABS(d); /* j=1  */
    slc_type val = t * d - dd + SLC_TYPE(0.5) * SLC_TYPE(7.9063148270660804288); /* j=0 */
    if (compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(SLC_TYPE(0.21e-17)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * slc_cheb_eval_synchrotron2a -- GSL port (synchrotron.c : synchrotron2a_cs)
 *
 * 17-term Chebyshev on t = (10−x)/(x+2), x > 4; interval [−1, 1] → y = t.
 * Used in the large-x asymptotic branch of slc_sf_synchrotron_2_r.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_cheb_eval_synchrotron2a(bool compute_err, slc_type t)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * t;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3e-17);                  dd = tmp; if (compute_err) e += FABS(d); /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.307e-16);                dd = tmp; if (compute_err) e += FABS(d); /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.319e-15);                dd = tmp; if (compute_err) e += FABS(d); /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.33301e-14);              dd = tmp; if (compute_err) e += FABS(d); /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.348023e-13);             dd = tmp; if (compute_err) e += FABS(d); /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3661323e-12);            dd = tmp; if (compute_err) e += FABS(d); /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.38623072e-11);           dd = tmp; if (compute_err) e += FABS(d); /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.410268149e-10);          dd = tmp; if (compute_err) e += FABS(d); /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.4380744214e-09);         dd = tmp; if (compute_err) e += FABS(d); /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.47196532914e-08);        dd = tmp; if (compute_err) e += FABS(d); /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.512832480138e-07);       dd = tmp; if (compute_err) e += FABS(d); /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.5648193141174e-06);      dd = tmp; if (compute_err) e += FABS(d); /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.63124427962699e-05);     dd = tmp; if (compute_err) e += FABS(d); /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.723430242132822e-04);    dd = tmp; if (compute_err) e += FABS(d); /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.8542384730114676e-03);   dd = tmp; if (compute_err) e += FABS(d); /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.10956237121807404e-01);  dd = tmp; if (compute_err) e += FABS(d); /* j=1  */
    slc_type val = t * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.020337094170713600); /* j=0 */
    if (compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(SLC_TYPE(0.3e-17)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_result slc_sf_synchrotron_2_r(bool compute_err, slc_type x)
{
    if (x < SLC_TYPE(0.0)) {
        /* domain error */
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(2.0) * SLC_TYPE(M_SQRT2) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
        /* near-zero Taylor: S2(x) ≈ 1.07476...·x^(1/3)·(1 − 1.17767...·x^(4/3)) */
        slc_type z   = pow(x, SLC_TYPE(1.0/3.0));
        slc_type cf  = SLC_TYPE(1.0) - SLC_TYPE(1.17767156510235e+00) * z * x;
        slc_type val = SLC_TYPE(1.07476412076723931836) * z * cf;
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else if (x <= SLC_TYPE(4.0)) {
        /* mid-range: two Chebyshev series on t = x²/8 − 1 */
        slc_type px  = pow(x, SLC_TYPE(1.0/3.0));
#if SYNCHROTRON_POW_INT_USE_SLC_SF
        slc_type px5 = slc_sf_pow_int(px, 5);
#else
        slc_type px5 = pow(x, SLC_TYPE(5.0/3.0));
#endif
        slc_type t   = x * x / SLC_TYPE(8.0) - SLC_TYPE(1.0);
        slc_result cr1 = slc_cheb_eval_synchrotron21(compute_err, t);
        slc_result cr2 = slc_cheb_eval_synchrotron22(compute_err, t);
        slc_type val = px * cr1.x - px5 * cr2.x;
        slc_type err = compute_err
            ? px * cr1.y + px5 * cr2.y
              + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else if (x < -SLC_TYPE(8.0) * SLC_TYPE(SLC_LOG_DBL_MIN) / SLC_TYPE(7.0)) {
        /* large-x asymptotic: √x · exp(c0−x) · C2a(t), t = (10−x)/(x+2) */
        slc_type c0  = SLC_TYPE(0.22579135264472743236); /* log(sqrt(π/2)) */
        slc_type t   = (SLC_TYPE(10.0) - x) / (x + SLC_TYPE(2.0));
        slc_result cr1 = slc_cheb_eval_synchrotron2a(compute_err, t);
        slc_type val = sqrt(x) * exp(c0 - x) * cr1.x;
        slc_type err = compute_err
            ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) * (FABS(c0 - x) + SLC_TYPE(1.0))
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else {
        /* underflow: exp(c0 − x) flushes to zero */
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
}
DEVICE_FUNC slc_type slc_sf_synchrotron_2(slc_type x) { return slc_sf_synchrotron_2_r(false, x).x; }

#endif
