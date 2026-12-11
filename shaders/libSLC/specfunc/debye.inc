#ifndef _SLC_SPECFUNC_DEBYE_INC_
#define _SLC_SPECFUNC_DEBYE_INC_


/* -------------------------------------------------------------------------
 * Chebyshev helpers -- one per debye order, all sharing the same
 * Clenshaw recurrence. Caller passes t = x*x/8.0 - 1.0.
 * Result is D(n,x) + linear_correction; caller subtracts n/(n+1) * x.
 * Source: debye.c adeb{1..6}_data.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_debye1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.9e-18);                     dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.109e-16);                   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.1376e-15);                  dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.17409e-14);                 dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.221473e-13);                dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2835431e-12);               dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.36574154e-11);              dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.476033489e-10);             dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.6264424787e-09);            dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.83583361188e-08);           dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.1135378197072e-06);         dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.15805467875030e-05);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.228222466701231e-04);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3511174770206480e-03);      dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.62329124554895770e-02);     dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1937213042189360089);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.4006597190381410194); /* j=0 */
}

DEVICE_FUNC slc_type slc_cheb_eval_debye2(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1e-18);                     dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.17e-17);                    dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.211e-16);                   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.2645e-15);                  dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.33378e-14);                 dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.423241e-13);                dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.5398057e-12);               dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.69317614e-11);              dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.897358589e-10);             dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.11731280087e-08);           dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.155237875826e-07);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.2086394303065e-06);         dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.28633826328811e-05);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.405257658950210e-04);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.6049109775346844e-03);      dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.102062656158046713e-01);    dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2863357204530719834);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.5943810232570770282); /* j=0 */
}

DEVICE_FUNC slc_type slc_cheb_eval_debye3(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.24e-17);                    dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.305e-16);                   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.3820e-15);                  dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.48076e-14);                 dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.607797e-13);                dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.7725074e-12);               dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.987963460e-11);             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1272796189e-09);            dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.16542099950e-08);           dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.217317613962e-07);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.2894032823539e-06);         dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.39243019598805e-05);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.546360009590824e-04);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.7963755380173816e-03);      dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.12945150184440869e-01);     dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.340068135211091751);        dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.707737068327440945); /* j=0 */
}

DEVICE_FUNC slc_type slc_cheb_eval_debye4(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.32e-17);                    dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.393e-16);                   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.4911e-15);                  dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.61648e-14);                 dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.777237e-13);                dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.9847265e-12);               dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.125470979e-10);             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1609383869e-09);            dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.20807099122e-08);           dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.271601187416e-07);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.3588083958759e-06);         dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.4815632982144e-05);         dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.66132916138933e-04);        dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.945679811437042e-03);       dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.14940907399031583e-01);     dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.374976783526892863);        dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.781869415020523460); /* j=0 */
}

DEVICE_FUNC slc_type slc_cheb_eval_debye5(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.39e-17);                    dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.475e-16);                   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.5925e-15);                  dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.74218e-14);                 dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.933329e-13);                dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.11790312e-11);              dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.149720049e-10);             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1912801633e-09);            dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.24613318171e-08);           dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.319456143678e-07);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.4190692330918e-06);         dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.55745985240273e-05);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.756730374875418e-04);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.10652138340664541e-02);     dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.164566764773099646e-01);    dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3994098857106266445);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.8340269546834530149); /* j=0 */
}

DEVICE_FUNC slc_type slc_cheb_eval_debye6(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.44e-17);                    dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.552e-16);                   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.6872e-15);                  dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.85893e-14);                 dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.1077580e-12);               dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.13575809e-11);              dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.171857387e-10);             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2187681983e-09);            dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.28030368010e-08);           dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.361950397806e-07);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.4718644465636e-06);         dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.62283611596189e-05);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.837118027357117e-04);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.11629852733494556e-02);     dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.176453849354067873e-01);    dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.4174375352339027746);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.8726727134130122113); /* j=0 */
}


/* -------------------------------------------------------------------------
 * Debye integral functions  D(n,x) = (n/x^n) * integral_0^x t^n/(e^t-1) dt
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_result slc_sf_debye_1_r(bool compute_err, slc_type x) {
    const slc_type val_inf  = SLC_TYPE(1.64493406684822644);
    const slc_type xcut     = -SLC_TYPE(SLC_LOG_DBL_MIN);
    const slc_type exp_thr  = -(SLC_TYPE(M_LN2) + SLC_TYPE(SLC_LOG_DBL_EPSILON));

    slc_type val, err;

    if (x < SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(2.0) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
        val = SLC_TYPE(1.0) - SLC_TYPE(0.25) * x + x * x / SLC_TYPE(36.0);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x <= SLC_TYPE(4.0)) {
        slc_type c = slc_cheb_eval_debye1(x * x / SLC_TYPE(8.0) - SLC_TYPE(1.0));
        val = c - SLC_TYPE(0.25) * x;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < exp_thr) {
        int      nexp = INT(xcut / x);
        slc_type ex   = exp(-x);
        slc_type xk   = SLC_TYPE(nexp) * x;
        slc_type rk   = SLC_TYPE(nexp);
        slc_type sum  = SLC_TYPE(0.0);
        for (int i = nexp; i >= 1; i--) {
            sum = sum * ex + (SLC_TYPE(1.0) + SLC_TYPE(1.0) / xk) / rk;
            rk -= SLC_TYPE(1.0);
            xk -= x;
        }
        val = val_inf / x - sum * ex;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < xcut) {
        val = (val_inf - exp(-x) * (x + SLC_TYPE(1.0))) / x;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        val = val_inf / x;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }

    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_debye_1(slc_type x) {
    return slc_sf_debye_1_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_debye_2_r(bool compute_err, slc_type x) {
    const slc_type val_inf  = SLC_TYPE(4.80822761263837714);
    const slc_type xcut     = -SLC_TYPE(SLC_LOG_DBL_MIN);
    const slc_type exp_thr  = -(SLC_TYPE(M_LN2) + SLC_TYPE(SLC_LOG_DBL_EPSILON));

    slc_type val, err;

    if (x < SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(2.0) * SLC_TYPE(M_SQRT2) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
        val = SLC_TYPE(1.0) - x / SLC_TYPE(3.0) + x * x / SLC_TYPE(24.0);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x <= SLC_TYPE(4.0)) {
        slc_type c = slc_cheb_eval_debye2(x * x / SLC_TYPE(8.0) - SLC_TYPE(1.0));
        val = c - x / SLC_TYPE(3.0);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < exp_thr) {
        int      nexp = INT(xcut / x);
        slc_type ex   = exp(-x);
        slc_type xk   = SLC_TYPE(nexp) * x;
        slc_type rk   = SLC_TYPE(nexp);
        slc_type sum  = SLC_TYPE(0.0);
        for (int i = nexp; i >= 1; i--) {
            slc_type xk_inv = SLC_TYPE(1.0) / xk;
            sum = sum * ex + (SLC_TYPE(1.0) + SLC_TYPE(2.0) * xk_inv + SLC_TYPE(2.0) * xk_inv * xk_inv) / rk;
            rk -= SLC_TYPE(1.0);
            xk -= x;
        }
        val = val_inf / (x * x) - SLC_TYPE(2.0) * sum * ex;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < xcut) {
        slc_type x2  = x * x;
        slc_type s   = SLC_TYPE(2.0) + SLC_TYPE(2.0) * x + x2;
        val = (val_inf - SLC_TYPE(2.0) * s * exp(-x)) / x2;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        val = val_inf / (x * x);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }

    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_debye_2(slc_type x) {
    return slc_sf_debye_2_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_debye_3_r(bool compute_err, slc_type x) {
    const slc_type val_inf  = SLC_TYPE(19.4818182068004875);
    const slc_type xcut     = -SLC_TYPE(SLC_LOG_DBL_MIN);
    const slc_type exp_thr  = -(SLC_TYPE(M_LN2) + SLC_TYPE(SLC_LOG_DBL_EPSILON));

    slc_type val, err;

    if (x < SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(2.0) * SLC_TYPE(M_SQRT2) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
        val = SLC_TYPE(1.0) - SLC_TYPE(3.0) * x / SLC_TYPE(8.0) + x * x / SLC_TYPE(20.0);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x <= SLC_TYPE(4.0)) {
        slc_type c = slc_cheb_eval_debye3(x * x / SLC_TYPE(8.0) - SLC_TYPE(1.0));
        val = c - SLC_TYPE(0.375) * x;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < exp_thr) {
        int      nexp = INT(xcut / x);
        slc_type ex   = exp(-x);
        slc_type xk   = SLC_TYPE(nexp) * x;
        slc_type rk   = SLC_TYPE(nexp);
        slc_type sum  = SLC_TYPE(0.0);
        for (int i = nexp; i >= 1; i--) {
            slc_type xk_inv = SLC_TYPE(1.0) / xk;
            sum = sum * ex + (((SLC_TYPE(6.0) * xk_inv + SLC_TYPE(6.0)) * xk_inv + SLC_TYPE(3.0)) * xk_inv + SLC_TYPE(1.0)) / rk;
            rk -= SLC_TYPE(1.0);
            xk -= x;
        }
        val = val_inf / (x * x * x) - SLC_TYPE(3.0) * sum * ex;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < xcut) {
        slc_type x2  = x * x;
        slc_type x3  = x2 * x;
        slc_type s   = SLC_TYPE(6.0) + SLC_TYPE(6.0) * x + SLC_TYPE(3.0) * x2 + x3;
        val = (val_inf - SLC_TYPE(3.0) * s * exp(-x)) / x3;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        val = val_inf / (x * x * x);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }

    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_debye_3(slc_type x) {
    return slc_sf_debye_3_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_debye_4_r(bool compute_err, slc_type x) {
    const slc_type val_inf  = SLC_TYPE(99.5450644937635129);
    const slc_type xcut     = -SLC_TYPE(SLC_LOG_DBL_MIN);
    const slc_type exp_thr  = -(SLC_TYPE(M_LN2) + SLC_TYPE(SLC_LOG_DBL_EPSILON));

    slc_type val, err;

    if (x < SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(2.0) * SLC_TYPE(M_SQRT2) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
        val = SLC_TYPE(1.0) - SLC_TYPE(2.0) * x / SLC_TYPE(5.0) + x * x / SLC_TYPE(18.0);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x <= SLC_TYPE(4.0)) {
        slc_type c = slc_cheb_eval_debye4(x * x / SLC_TYPE(8.0) - SLC_TYPE(1.0));
        val = c - SLC_TYPE(2.0) * x / SLC_TYPE(5.0);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < exp_thr) {
        int      nexp = INT(xcut / x);
        slc_type ex   = exp(-x);
        slc_type xk   = SLC_TYPE(nexp) * x;
        slc_type rk   = SLC_TYPE(nexp);
        slc_type sum  = SLC_TYPE(0.0);
        for (int i = nexp; i >= 1; i--) {
            slc_type xk_inv = SLC_TYPE(1.0) / xk;
            sum = sum * ex + ((((SLC_TYPE(24.0) * xk_inv + SLC_TYPE(24.0)) * xk_inv + SLC_TYPE(12.0)) * xk_inv + SLC_TYPE(4.0)) * xk_inv + SLC_TYPE(1.0)) / rk;
            rk -= SLC_TYPE(1.0);
            xk -= x;
        }
        slc_type x2 = x * x;
        val = val_inf / (x2 * x2) - SLC_TYPE(4.0) * sum * ex;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < xcut) {
        slc_type x2 = x * x;
        slc_type x4 = x2 * x2;
        slc_type s  = SLC_TYPE(24.0) + SLC_TYPE(24.0) * x + SLC_TYPE(12.0) * x2 + SLC_TYPE(4.0) * x2 * x + x4;
        val = (val_inf - SLC_TYPE(4.0) * s * exp(-x)) / x4;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        slc_type x2 = x * x;
        val = val_inf / (x2 * x2);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }

    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_debye_4(slc_type x) {
    return slc_sf_debye_4_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_debye_5_r(bool compute_err, slc_type x) {
    const slc_type val_inf  = SLC_TYPE(610.405837190669483828710757875);
    const slc_type xcut     = -SLC_TYPE(SLC_LOG_DBL_MIN);
    const slc_type exp_thr  = -(SLC_TYPE(M_LN2) + SLC_TYPE(SLC_LOG_DBL_EPSILON));

    slc_type val, err;

    if (x < SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(2.0) * SLC_TYPE(M_SQRT2) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
        val = SLC_TYPE(1.0) - SLC_TYPE(5.0) * x / SLC_TYPE(12.0) + SLC_TYPE(5.0) * x * x / SLC_TYPE(84.0);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x <= SLC_TYPE(4.0)) {
        slc_type c = slc_cheb_eval_debye5(x * x / SLC_TYPE(8.0) - SLC_TYPE(1.0));
        val = c - SLC_TYPE(5.0) * x / SLC_TYPE(12.0);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < exp_thr) {
        int      nexp = INT(xcut / x);
        slc_type ex   = exp(-x);
        slc_type xk   = SLC_TYPE(nexp) * x;
        slc_type rk   = SLC_TYPE(nexp);
        slc_type sum  = SLC_TYPE(0.0);
        for (int i = nexp; i >= 1; i--) {
            slc_type xk_inv = SLC_TYPE(1.0) / xk;
            sum = sum * ex + (((((SLC_TYPE(120.0) * xk_inv + SLC_TYPE(120.0)) * xk_inv + SLC_TYPE(60.0)) * xk_inv + SLC_TYPE(20.0)) * xk_inv + SLC_TYPE(5.0)) * xk_inv + SLC_TYPE(1.0)) / rk;
            rk -= SLC_TYPE(1.0);
            xk -= x;
        }
        slc_type x2 = x * x;
        slc_type x4 = x2 * x2;
        val = val_inf / (x4 * x) - SLC_TYPE(5.0) * sum * ex;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < xcut) {
        slc_type x2 = x * x;
        slc_type x4 = x2 * x2;
        slc_type x5 = x4 * x;
        slc_type s  = SLC_TYPE(120.0) + SLC_TYPE(120.0) * x + SLC_TYPE(60.0) * x2 + SLC_TYPE(20.0) * x2 * x + SLC_TYPE(5.0) * x4 + x5;
        val = (val_inf - SLC_TYPE(5.0) * s * exp(-x)) / x5;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        slc_type x2 = x * x;
        slc_type x4 = x2 * x2;
        val = val_inf / (x4 * x);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }

    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_debye_5(slc_type x) {
    return slc_sf_debye_5_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_debye_6_r(bool compute_err, slc_type x) {
    const slc_type val_inf  = SLC_TYPE(4356.06887828990661194792541535);
    const slc_type xcut     = -SLC_TYPE(SLC_LOG_DBL_MIN);
    const slc_type exp_thr  = -(SLC_TYPE(M_LN2) + SLC_TYPE(SLC_LOG_DBL_EPSILON));

    slc_type val, err;

    if (x < SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(2.0) * SLC_TYPE(M_SQRT2) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
        val = SLC_TYPE(1.0) - SLC_TYPE(3.0) * x / SLC_TYPE(7.0) + x * x / SLC_TYPE(16.0);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x <= SLC_TYPE(4.0)) {
        slc_type c = slc_cheb_eval_debye6(x * x / SLC_TYPE(8.0) - SLC_TYPE(1.0));
        val = c - SLC_TYPE(3.0) * x / SLC_TYPE(7.0);
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < exp_thr) {
        int      nexp = INT(xcut / x);
        slc_type ex   = exp(-x);
        slc_type xk   = SLC_TYPE(nexp) * x;
        slc_type rk   = SLC_TYPE(nexp);
        slc_type sum  = SLC_TYPE(0.0);
        for (int i = nexp; i >= 1; i--) {
            slc_type xk_inv = SLC_TYPE(1.0) / xk;
            sum = sum * ex + ((((((SLC_TYPE(720.0) * xk_inv + SLC_TYPE(720.0)) * xk_inv + SLC_TYPE(360.0)) * xk_inv + SLC_TYPE(120.0)) * xk_inv + SLC_TYPE(30.0)) * xk_inv + SLC_TYPE(6.0)) * xk_inv + SLC_TYPE(1.0)) / rk;
            rk -= SLC_TYPE(1.0);
            xk -= x;
        }
        slc_type x2 = x * x;
        slc_type x6 = x2 * x2 * x2;
        val = val_inf / x6 - SLC_TYPE(6.0) * sum * ex;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < xcut) {
        slc_type x2 = x * x;
        slc_type x4 = x2 * x2;
        slc_type x6 = x4 * x2;
        slc_type s  = SLC_TYPE(720.0) + SLC_TYPE(720.0) * x + SLC_TYPE(360.0) * x2 + SLC_TYPE(120.0) * x2 * x + SLC_TYPE(30.0) * x4 + SLC_TYPE(6.0) * x4 * x + x6;
        val = (val_inf - SLC_TYPE(6.0) * s * exp(-x)) / x6;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        slc_type x2 = x * x;
        slc_type x6 = x2 * x2 * x2;
        val = val_inf / x6;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }

    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_debye_6(slc_type x) {
    return slc_sf_debye_6_r(false, x).x;
}

#endif
