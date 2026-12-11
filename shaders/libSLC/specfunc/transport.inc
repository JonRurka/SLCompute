#ifndef _SLC_SPECFUNC_TRANSPORT_INC_
#define _SLC_SPECFUNC_TRANSPORT_INC_


/* -------------------------------------------------------------------------
 * slc_transport_sumexp -- large-x exponential correction sum (shared)
 * sum_{k=numexp..1} [product_{j=1}^{order}(1 + j/(k*x))] * t^(k-1)
 * t = exp(-x) for x < -log(DBL_EPSILON); t = 1.0 for the near-asymptotic branch.
 * Source: transport.c transport_sumexp().
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_transport_sumexp(int numexp, int order, slc_type t, slc_type x) {
    slc_type rk     = SLC_TYPE(numexp);
    slc_type sumexp = SLC_TYPE(0.0);
    for (int k = 1; k <= numexp; k++) {
        slc_type sum2 = SLC_TYPE(1.0);
        slc_type xk   = SLC_TYPE(1.0) / (rk * x);
        slc_type xk1  = SLC_TYPE(1.0);
        for (int j = 1; j <= order; j++) {
            sum2 = sum2 * xk1 * xk + SLC_TYPE(1.0);
            xk1 += SLC_TYPE(1.0);
        }
        sumexp *= t;
        sumexp += sum2;
        rk -= SLC_TYPE(1.0);
    }
    return sumexp;
}


/* -------------------------------------------------------------------------
 * Chebyshev helpers -- one per transport order, all sharing the same
 * Clenshaw recurrence (order=17, 18 coefficients).
 * Caller passes t = x*x/8.0 - 1.0; result is J(n,x) / x^(n-1).
 * Source: transport.c transport{2,3,4,5}_data.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_transport2(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.19e-17);                 dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.23e-16);                 dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.265e-15);                dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3111e-14);               dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.36422e-13);              dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.425961e-12);             dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.49747619e-11);           dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.579946394e-10);          dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.6744565684e-09);         dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.78177169833e-08);        dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.901911304223e-07);       dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.10333498445756e-05);     dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.117155795867579e-04);    dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1306541324415708e-03);   dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.14195330326305613e-02);  dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.148213819946936338e-01); dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.147735359946794490);     dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(1.671760446434538503); /* j=0 */
}

DEVICE_FUNC slc_type slc_cheb_eval_transport3(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.19e-17);                    dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.219e-16);                   dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.256e-15);                   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.29892e-14);                 dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.348971e-13);                dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.4067695e-12);               dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.47321395e-11);              dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.549118282e-10);             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.6350594779e-09);            dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.73109099278e-08);           dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.836221212858e-07);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.9474663385302e-06);         dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.105815992124423e-04);       dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1155099769392855e-03);      dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.12144015203698307e-02);     dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.119778084819657810e-01);    dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.105674387705058533);        dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.762012543243872007); /* j=0 */
}

DEVICE_FUNC slc_type slc_cheb_eval_transport4(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.18e-17);                    dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.211e-16);                   dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.2467e-15);                  dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.28767e-14);                 dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.334936e-13);                dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3892159e-12);               dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.45118382e-11);              dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.521366241e-10);             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.5999571076e-09);            dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.68649886141e-08);           dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.779321207981e-07);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.8745544408515e-06);         dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.96442705485899e-05);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1034506245030405e-03);      dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.10599339359820151e-02);     dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1002700665975162973e-01);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.8175378810321083956e-01);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.4807570994615110579); /* j=0 */
}

DEVICE_FUNC slc_type slc_cheb_eval_transport5(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.18e-17);                    dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.21e-16);                    dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.238e-15);                   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2772e-14);                  dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.32198e-13);                 dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.373100e-12);                dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.4310940e-11);               dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.49625598e-10);              dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.568490283e-09);             dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.646971455e-08);             dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.72957654233e-07);           dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.811914989145e-06);          dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.88571319340833e-05);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.936324806081513e-04);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.9396682223755538e-03);      dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.8611072656883309e-02);      dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.66456988976050428e-01);     dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.347777777133910789); /* j=0 */
}


/* -------------------------------------------------------------------------
 * Transport integral functions  J(n,x) = integral_0^x t^n e^t/(e^t-1)^2 dt
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_result slc_sf_transport_2_r(bool compute_err, slc_type x) {
    const slc_type val_inf         = SLC_TYPE(3.289868133696452873);
    const slc_type neg_log_dbl_eps = SLC_TYPE(36.04365038);
    const slc_type log_dbl_eps     = SLC_TYPE(-36.04365038);
    const slc_type two_over_eps    = SLC_TYPE(2.0) / SLC_TYPE(SLC_DBL_EPSILON);

    slc_type val, err;

    if (x < SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(3.0) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
        val = x;
        err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * FABS(x) + x * x * SLC_TYPE(0.5)
                          : SLC_TYPE(0.0);
    } else if (x <= SLC_TYPE(4.0)) {
        slc_type c = slc_cheb_eval_transport2(x * x / SLC_TYPE(8.0) - SLC_TYPE(1.0));
        val = x * c;
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                          : SLC_TYPE(0.0);
    } else if (x < neg_log_dbl_eps) {
        int      numexp = INT(neg_log_dbl_eps / x) + 1;
        slc_type se     = slc_transport_sumexp(numexp, 2, exp(-x), x);
        slc_type t      = SLC_TYPE(2.0) * log(x) - x + log(se);
        if (t < log_dbl_eps) {
            val = val_inf;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val_inf
                              : SLC_TYPE(0.0);
        } else {
            slc_type et = exp(t);
            val = val_inf - et;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (val_inf + FABS(t) * et)
                              : SLC_TYPE(0.0);
        }
    } else if (x < two_over_eps) {
        slc_type se = slc_transport_sumexp(1, 2, SLC_TYPE(1.0), x);
        slc_type t  = SLC_TYPE(2.0) * log(x) - x + log(se);
        if (t < log_dbl_eps) {
            val = val_inf;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val_inf
                              : SLC_TYPE(0.0);
        } else {
            slc_type et = exp(t);
            val = val_inf - et;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (val_inf + (FABS(t) + SLC_TYPE(1.0)) * et)
                              : SLC_TYPE(0.0);
        }
    } else {
        slc_type t = SLC_TYPE(2.0) * log(x) - x;
        if (t < log_dbl_eps) {
            val = val_inf;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val_inf
                              : SLC_TYPE(0.0);
        } else {
            slc_type et = exp(t);
            val = val_inf - et;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (val_inf + (FABS(t) + SLC_TYPE(1.0)) * et)
                              : SLC_TYPE(0.0);
        }
    }

    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_transport_2(slc_type x) {
    return slc_sf_transport_2_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_transport_3_r(bool compute_err, slc_type x) {
    const slc_type val_inf         = SLC_TYPE(7.212341418957121941);
    const slc_type neg_log_dbl_eps = SLC_TYPE(36.04365038);
    const slc_type log_dbl_eps     = SLC_TYPE(-36.04365038);
    const slc_type three_over_eps  = SLC_TYPE(3.0) / SLC_TYPE(SLC_DBL_EPSILON);

    slc_type val, err;

    if (x < SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(3.0) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
        val = SLC_TYPE(0.5) * x * x;
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                          : SLC_TYPE(0.0);
    } else if (x <= SLC_TYPE(4.0)) {
        slc_type x2 = x * x;
        slc_type c  = slc_cheb_eval_transport3(x2 / SLC_TYPE(8.0) - SLC_TYPE(1.0));
        val = x2 * c;
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                          : SLC_TYPE(0.0);
    } else if (x < neg_log_dbl_eps) {
        int      numexp = INT(neg_log_dbl_eps / x) + 1;
        slc_type se     = slc_transport_sumexp(numexp, 3, exp(-x), x);
        slc_type t      = SLC_TYPE(3.0) * log(x) - x + log(se);
        if (t < log_dbl_eps) {
            val = val_inf;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val_inf
                              : SLC_TYPE(0.0);
        } else {
            slc_type et = exp(t);
            val = val_inf - et;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (val_inf + FABS(t) * et)
                              : SLC_TYPE(0.0);
        }
    } else if (x < three_over_eps) {
        slc_type se = slc_transport_sumexp(1, 3, SLC_TYPE(1.0), x);
        slc_type t  = SLC_TYPE(3.0) * log(x) - x + log(se);
        if (t < log_dbl_eps) {
            val = val_inf;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val_inf
                              : SLC_TYPE(0.0);
        } else {
            slc_type et = exp(t);
            val = val_inf - et;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (val_inf + (FABS(t) + SLC_TYPE(1.0)) * et)
                              : SLC_TYPE(0.0);
        }
    } else {
        slc_type t = SLC_TYPE(3.0) * log(x) - x;
        if (t < log_dbl_eps) {
            val = val_inf;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val_inf
                              : SLC_TYPE(0.0);
        } else {
            slc_type et = exp(t);
            val = val_inf - et;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (val_inf + (FABS(t) + SLC_TYPE(1.0)) * et)
                              : SLC_TYPE(0.0);
        }
    }

    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_transport_3(slc_type x) {
    return slc_sf_transport_3_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_transport_4_r(bool compute_err, slc_type x) {
    const slc_type val_inf         = SLC_TYPE(25.97575760906731660);
    const slc_type neg_log_dbl_eps = SLC_TYPE(36.04365038);
    const slc_type log_dbl_eps     = SLC_TYPE(-36.04365038);
    const slc_type three_over_eps  = SLC_TYPE(3.0) / SLC_TYPE(SLC_DBL_EPSILON);

    slc_type val, err;

    if (x < SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(3.0) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
        val = x * x * x / SLC_TYPE(3.0);
        err = compute_err ? SLC_TYPE(3.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                          : SLC_TYPE(0.0);
    } else if (x <= SLC_TYPE(4.0)) {
        slc_type x2 = x * x;
        slc_type c  = slc_cheb_eval_transport4(x2 / SLC_TYPE(8.0) - SLC_TYPE(1.0));
        val = x2 * x * c;
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                          : SLC_TYPE(0.0);
    } else if (x < neg_log_dbl_eps) {
        int      numexp = INT(neg_log_dbl_eps / x) + 1;
        slc_type se     = slc_transport_sumexp(numexp, 4, exp(-x), x);
        slc_type t      = SLC_TYPE(4.0) * log(x) - x + log(se);
        if (t < log_dbl_eps) {
            val = val_inf;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val_inf
                              : SLC_TYPE(0.0);
        } else {
            slc_type et = exp(t);
            val = val_inf - et;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (val_inf + (FABS(t) + SLC_TYPE(1.0)) * et)
                              : SLC_TYPE(0.0);
        }
    } else if (x < three_over_eps) {
        slc_type se = slc_transport_sumexp(1, 4, SLC_TYPE(1.0), x);
        slc_type t  = SLC_TYPE(4.0) * log(x) - x + log(se);
        if (t < log_dbl_eps) {
            val = val_inf;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val_inf
                              : SLC_TYPE(0.0);
        } else {
            slc_type et = exp(t);
            val = val_inf - et;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (val_inf + (FABS(t) + SLC_TYPE(1.0)) * et)
                              : SLC_TYPE(0.0);
        }
    } else {
        slc_type t = SLC_TYPE(4.0) * log(x) - x;
        if (t < log_dbl_eps) {
            val = val_inf;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val_inf
                              : SLC_TYPE(0.0);
        } else {
            slc_type et = exp(t);
            val = val_inf - et;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (val_inf + (FABS(t) + SLC_TYPE(1.0)) * et)
                              : SLC_TYPE(0.0);
        }
    }

    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_transport_4(slc_type x) {
    return slc_sf_transport_4_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_transport_5_r(bool compute_err, slc_type x) {
    const slc_type val_inf         = SLC_TYPE(124.4313306172043912);
    const slc_type neg_log_dbl_eps = SLC_TYPE(36.04365038);
    const slc_type log_dbl_eps     = SLC_TYPE(-36.04365038);
    const slc_type three_over_eps  = SLC_TYPE(3.0) / SLC_TYPE(SLC_DBL_EPSILON);

    slc_type val, err;

    if (x < SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(3.0) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
        slc_type x2 = x * x;
        val = x2 * x2 / SLC_TYPE(4.0);
        err = compute_err ? SLC_TYPE(4.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                          : SLC_TYPE(0.0);
    } else if (x <= SLC_TYPE(4.0)) {
        slc_type x2 = x * x;
        slc_type c  = slc_cheb_eval_transport5(x2 / SLC_TYPE(8.0) - SLC_TYPE(1.0));
        val = x2 * x2 * c;
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                          : SLC_TYPE(0.0);
    } else if (x < neg_log_dbl_eps) {
        int      numexp = INT(neg_log_dbl_eps / x) + 1;
        slc_type se     = slc_transport_sumexp(numexp, 5, exp(-x), x);
        slc_type t      = SLC_TYPE(5.0) * log(x) - x + log(se);
        if (t < log_dbl_eps) {
            val = val_inf;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val_inf
                              : SLC_TYPE(0.0);
        } else {
            slc_type et = exp(t);
            val = val_inf - et;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (val_inf + (FABS(t) + SLC_TYPE(1.0)) * et)
                              : SLC_TYPE(0.0);
        }
    } else if (x < three_over_eps) {
        slc_type se = slc_transport_sumexp(1, 5, SLC_TYPE(1.0), x);
        slc_type t  = SLC_TYPE(5.0) * log(x) - x + log(se);
        if (t < log_dbl_eps) {
            val = val_inf;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val_inf
                              : SLC_TYPE(0.0);
        } else {
            slc_type et = exp(t);
            val = val_inf - et;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (val_inf + (FABS(t) + SLC_TYPE(1.0)) * et)
                              : SLC_TYPE(0.0);
        }
    } else {
        slc_type t = SLC_TYPE(5.0) * log(x) - x;
        if (t < log_dbl_eps) {
            val = val_inf;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val_inf
                              : SLC_TYPE(0.0);
        } else {
            slc_type et = exp(t);
            val = val_inf - et;
            err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (val_inf + (FABS(t) + SLC_TYPE(1.0)) * et)
                              : SLC_TYPE(0.0);
        }
    }

    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_transport_5(slc_type x) {
    return slc_sf_transport_5_r(false, x).x;
}

#endif
