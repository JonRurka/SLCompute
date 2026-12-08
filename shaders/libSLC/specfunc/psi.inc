#ifndef _SLC_SPECFUNC_PSI_INC_
#define _SLC_SPECFUNC_PSI_INC_

/* Chebyshev eval of psi(x) on (-2, 2); t = 2v-1 where v is the fractional shift into [0,1] */
slc_result slc_psi_cheb(bool compute_err, slc_type t)
{
    const slc_type c[23] = slc_type[23](
        SLC_TYPE(-0.038057080835217922),
        SLC_TYPE( 0.491415393029387130),
        SLC_TYPE(-0.056815747821244730),
        SLC_TYPE( 0.008357821225914313),
        SLC_TYPE(-0.001333232857994342),
        SLC_TYPE( 0.000220313287069308),
        SLC_TYPE(-0.000037040238178456),
        SLC_TYPE( 0.000006283793654854),
        SLC_TYPE(-0.000001071263908506),
        SLC_TYPE( 0.000000183128394654),
        SLC_TYPE(-0.000000031353509361),
        SLC_TYPE( 0.000000005372808776),
        SLC_TYPE(-0.000000000921168141),
        SLC_TYPE( 0.000000000157981265),
        SLC_TYPE(-0.000000000027098646),
        SLC_TYPE( 0.000000000004648722),
        SLC_TYPE(-0.000000000000797527),
        SLC_TYPE( 0.000000000000136827),
        SLC_TYPE(-0.000000000000023475),
        SLC_TYPE( 0.000000000000004027),
        SLC_TYPE(-0.000000000000000691),
        SLC_TYPE( 0.000000000000000118),
        SLC_TYPE(-0.000000000000000020)
    );

    slc_type y2 = SLC_TYPE(2.0) * t;
    slc_type d  = SLC_TYPE(0.0);
    slc_type dd = SLC_TYPE(0.0);
    slc_type e  = SLC_TYPE(0.0);

    for (int j = 22; j >= 1; j--) {
        slc_type tmp = d;
        d  = y2*d - dd + c[j];
        dd = tmp;
        if (compute_err) e += FABS(d);
    }

    slc_type val = t*d - dd + SLC_TYPE(0.5)*c[0];
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(c[18]) : SLC_TYPE(0.0);
    return slc_result(val, err);
}

/* Chebyshev eval of asymptotic correction for psi(x), |x| >= 2; t = 8/x² - 1 */
slc_result slc_psi_cheb_a(bool compute_err, slc_type t)
{
    const slc_type c[16] = slc_type[16](
        SLC_TYPE(-0.0204749044678185),
        SLC_TYPE(-0.0101801271534859),
        SLC_TYPE( 0.0000559718725387),
        SLC_TYPE(-0.0000012917176570),
        SLC_TYPE( 0.0000000572858606),
        SLC_TYPE(-0.0000000038213539),
        SLC_TYPE( 0.0000000003397434),
        SLC_TYPE(-0.0000000000374838),
        SLC_TYPE( 0.0000000000048990),
        SLC_TYPE(-0.0000000000007344),
        SLC_TYPE( 0.0000000000001233),
        SLC_TYPE(-0.0000000000000228),
        SLC_TYPE( 0.0000000000000045),
        SLC_TYPE(-0.0000000000000009),
        SLC_TYPE( 0.0000000000000002),
        SLC_TYPE(-0.0000000000000000)
    );

    slc_type y2 = SLC_TYPE(2.0) * t;
    slc_type d  = SLC_TYPE(0.0);
    slc_type dd = SLC_TYPE(0.0);
    slc_type e  = SLC_TYPE(0.0);

    for (int j = 15; j >= 1; j--) {
        slc_type tmp = d;
        d  = y2*d - dd + c[j];
        dd = tmp;
        if (compute_err) e += FABS(d);
    }

    slc_type val = t*d - dd + SLC_TYPE(0.5)*c[0];
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(c[10]) : SLC_TYPE(0.0);
    return slc_result(val, err);
}

slc_result slc_sf_psi_r(bool compute_err, slc_type x)
{
    slc_type y = FABS(x);

    if (x == SLC_TYPE(0.0) || x == SLC_TYPE(-1.0) || x == SLC_TYPE(-2.0)) {
        return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (y >= SLC_TYPE(2.0)) {
        slc_type   t  = SLC_TYPE(8.0) / (y * y) - SLC_TYPE(1.0);
        slc_result ch = slc_psi_cheb_a(compute_err, t);
        if (x < SLC_TYPE(0.0)) {
            slc_type s = sin(SLC_TYPE(M_PI) * x);
            slc_type c = cos(SLC_TYPE(M_PI) * x);
            if (FABS(s) < SLC_TYPE(2.0) * SLC_TYPE(SLC_SQRT_DBL_MIN)) {
                return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
            }
            slc_type val = log(y) - SLC_TYPE(0.5) / x + ch.x - SLC_TYPE(M_PI) * c / s;
            slc_type err = compute_err
                           ? SLC_TYPE(M_PI) * y * SLC_TYPE(SLC_DBL_EPSILON) / (s * s)
                             + ch.y + SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                           : SLC_TYPE(0.0);
            return slc_result(val, err);
        }
        else {
            slc_type val = log(y) - SLC_TYPE(0.5) / x + ch.x;
            slc_type err = compute_err ? ch.y + SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
            return slc_result(val, err);
        }
    }
    else if (x < SLC_TYPE(-1.0)) {
        slc_type   v   = x + SLC_TYPE(2.0);
        slc_type   t1  = SLC_TYPE(1.0) / x;
        slc_type   t2  = SLC_TYPE(1.0) / (x + SLC_TYPE(1.0));
        slc_type   t3  = SLC_TYPE(1.0) / v;
        slc_result ch  = slc_psi_cheb(compute_err, SLC_TYPE(2.0) * v - SLC_TYPE(1.0));
        slc_type   val = -(t1 + t2 + t3) + ch.x;
        slc_type   err = compute_err
                         ? SLC_TYPE(SLC_DBL_EPSILON) * (FABS(t1) + FABS(x / (t2*t2)) + FABS(x / (t3*t3)))
                           + ch.y + SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                         : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else if (x < SLC_TYPE(0.0)) {
        slc_type   v   = x + SLC_TYPE(1.0);
        slc_type   t1  = SLC_TYPE(1.0) / x;
        slc_type   t2  = SLC_TYPE(1.0) / v;
        slc_result ch  = slc_psi_cheb(compute_err, SLC_TYPE(2.0) * v - SLC_TYPE(1.0));
        slc_type   val = -(t1 + t2) + ch.x;
        slc_type   err = compute_err
                         ? SLC_TYPE(SLC_DBL_EPSILON) * (FABS(t1) + FABS(x / (t2*t2)))
                           + ch.y + SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                         : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else if (x < SLC_TYPE(1.0)) {
        slc_type   t1  = SLC_TYPE(1.0) / x;
        slc_result ch  = slc_psi_cheb(compute_err, SLC_TYPE(2.0) * x - SLC_TYPE(1.0));
        slc_type   val = -t1 + ch.x;
        slc_type   err = compute_err
                         ? SLC_TYPE(SLC_DBL_EPSILON) * t1 + ch.y + SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                         : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else {
        slc_type   v   = x - SLC_TYPE(1.0);
        slc_result ch  = slc_psi_cheb(compute_err, SLC_TYPE(2.0) * v - SLC_TYPE(1.0));
        slc_type   err = compute_err ? ch.y + SLC_TYPE(SLC_DBL_EPSILON) * FABS(ch.x) : SLC_TYPE(0.0);
        return slc_result(ch.x, err);
    }
}

slc_type slc_sf_psi(slc_type x) { return slc_sf_psi_r(false, x).x; }

/* trigamma recurrence + Bernoulli asymptotic for x > 0 */
slc_result slc_psi1_xg0(bool compute_err, slc_type x)
{
    slc_type sum = SLC_TYPE(0.0);
    slc_type v   = x;
    for (int k = 0; k < 15; k++) {
        if (v >= SLC_TYPE(10.0)) break;
        sum += SLC_TYPE(1.0) / (v * v);
        v   += SLC_TYPE(1.0);
    }
    slc_type t   = SLC_TYPE(1.0) / v;
    slc_type t2  = t  * t;
    slc_type t3  = t2 * t;
    slc_type t5  = t3 * t2;
    slc_type t7  = t5 * t2;
    slc_type t9  = t7 * t2;
    slc_type t11 = t9 * t2;
    slc_type asymp = t + SLC_TYPE(0.5)*t2 + t3*SLC_TYPE(1.0/6.0)
                       - t5*SLC_TYPE(1.0/30.0)
                       + t7*SLC_TYPE(1.0/42.0)
                       - t9*SLC_TYPE(1.0/30.0)
                       + t11*SLC_TYPE(5.0/66.0);
    slc_type val = asymp + sum;
    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return slc_result(val, err);
}

slc_result slc_sf_psi_1_r(bool compute_err, slc_type x)
{
    if (x == SLC_TYPE(0.0) || (x < SLC_TYPE(0.0) && x == floor(x))) {
        return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (x > SLC_TYPE(0.0)) {
        return slc_psi1_xg0(compute_err, x);
    }
    else if (x > SLC_TYPE(-5.0)) {
        /* A+S 6.4.6: shift to fx = x+M in (0,1], accumulate pole terms */
        int      M   = int(-floor(x));
        slc_type fx  = x + slc_type(M);
        if (fx == SLC_TYPE(0.0)) return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
        slc_type sum = SLC_TYPE(0.0);
        for (int m = 0; m < M; m++) {
            slc_type xm = x + SLC_TYPE(m);
            sum += SLC_TYPE(1.0) / (xm * xm);
        }
        slc_result r   = slc_psi1_xg0(compute_err, fx);
        slc_type   val = r.x + sum;
        slc_type   err = compute_err
                         ? r.y + SLC_TYPE(M) * SLC_TYPE(SLC_DBL_EPSILON) * sum
                         : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else {
        /* A+S 6.4.7: reflection ψ₁(x) = π²/sin²(πx) − ψ₁(1−x) */
        slc_type   s   = sin(SLC_TYPE(M_PI) * x);
        slc_type   d   = SLC_TYPE(M_PI) * SLC_TYPE(M_PI) / (s * s);
        slc_result r   = slc_psi1_xg0(compute_err, SLC_TYPE(1.0) - x);
        slc_type   val = d - r.x;
        slc_type   err = compute_err
                         ? r.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * d
                         : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
}

slc_type slc_sf_psi_1(slc_type x) { return slc_sf_psi_1_r(false, x).x; }

/* Chebyshev eval of r1py: Re(ψ(1+iy)) + M_EULER − y²/(1+y²) − y²/(2(4+y²)), 1 < y < 10; x=(2y−11)/9 */
slc_result slc_psi1piy_cheb(bool compute_err, slc_type t)
{
    const slc_type c[30] = slc_type[30](
        SLC_TYPE( 1.59888328244976954803168395603),
        SLC_TYPE( 0.67905625353213463845115658455),
        SLC_TYPE(-0.068485802980122530009506482524),
        SLC_TYPE(-0.005788184183095866792008831182),
        SLC_TYPE( 0.008511258167108615980419855648),
        SLC_TYPE(-0.004042656134699693434334556409),
        SLC_TYPE( 0.001352328406159402601778462956),
        SLC_TYPE(-0.000311646563930660566674525382),
        SLC_TYPE( 0.000018507563785249135437219139),
        SLC_TYPE( 0.000028348705427529850296492146),
        SLC_TYPE(-0.000019487536014574535567541960),
        SLC_TYPE( 8.0709788710834469408621587335e-06),
        SLC_TYPE(-2.2983564321340518037060346561e-06),
        SLC_TYPE( 3.0506629599604749843855962658e-07),
        SLC_TYPE( 1.3042238632418364610774284846e-07),
        SLC_TYPE(-1.2308657181048950589464690208e-07),
        SLC_TYPE( 5.7710855710682427240667414345e-08),
        SLC_TYPE(-1.8275559342450963966092636354e-08),
        SLC_TYPE( 3.1020471300626589420759518930e-09),
        SLC_TYPE( 6.8989327480593812470039430640e-10),
        SLC_TYPE(-8.7182290258923059852334818997e-10),
        SLC_TYPE( 4.4069147710243611798213548777e-10),
        SLC_TYPE(-1.4727311099198535963467200277e-10),
        SLC_TYPE( 2.7589682523262644748825844248e-11),
        SLC_TYPE( 4.1871826756975856411554363568e-12),
        SLC_TYPE(-6.5673460487260087541400767340e-12),
        SLC_TYPE( 3.4487900886723214020103638000e-12),
        SLC_TYPE(-1.1807251417448690607973794078e-12),
        SLC_TYPE( 2.3798314343969589258709315574e-13),
        SLC_TYPE( 2.1663630410818831824259465821e-15)
    );

    slc_type y2 = SLC_TYPE(2.0) * t;
    slc_type d  = SLC_TYPE(0.0);
    slc_type dd = SLC_TYPE(0.0);
    slc_type e  = SLC_TYPE(0.0);

    for (int j = 29; j >= 1; j--) {
        slc_type tmp = d;
        d  = y2*d - dd + c[j];
        dd = tmp;
        if (compute_err) e += FABS(d);
    }

    slc_type val = t*d - dd + SLC_TYPE(0.5)*c[0];
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(c[18]) : SLC_TYPE(0.0);
    return slc_result(val, err);
}

slc_result slc_sf_psi_1piy_r(bool compute_err, slc_type y)
{
    slc_type ay = FABS(y);

    if (ay > SLC_TYPE(1000.0)) {
        /* A+S 6.3.19, 3-term */
        slc_type yi2 = SLC_TYPE(1.0) / (ay * ay);
        slc_type lny = log(ay);
        slc_type sum = yi2 * (SLC_TYPE(1.0/12.0) + yi2 * (SLC_TYPE(1.0/120.0) + yi2 * SLC_TYPE(1.0/252.0)));
        slc_type val = lny + sum;
        slc_type err = compute_err
                       ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (FABS(lny) + FABS(sum))
                       : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else if (ay > SLC_TYPE(10.0)) {
        /* A+S 6.3.19, 6-term */
        slc_type yi2 = SLC_TYPE(1.0) / (ay * ay);
        slc_type lny = log(ay);
        slc_type sum = yi2 * (SLC_TYPE(1.0/12.0) +
                       yi2 * (SLC_TYPE(1.0/120.0) +
                       yi2 * (SLC_TYPE(1.0/252.0) +
                       yi2 * (SLC_TYPE(1.0/240.0) +
                       yi2 * (SLC_TYPE(1.0/132.0) + SLC_TYPE(691.0/32760.0) * yi2)))));
        slc_type val = lny + sum;
        slc_type err = compute_err
                       ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (FABS(lny) + FABS(sum))
                       : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else if (ay > SLC_TYPE(1.0)) {
        /* Chebyshev on x=(2y−11)/9, correction v=y²·(1/(1+y²)+0.5/(4+y²)) */
        slc_type   y2  = ay * ay;
        slc_type   x   = (SLC_TYPE(2.0) * ay - SLC_TYPE(11.0)) / SLC_TYPE(9.0);
        slc_type   v   = y2 * (SLC_TYPE(1.0) / (SLC_TYPE(1.0) + y2) + SLC_TYPE(0.5) / (SLC_TYPE(4.0) + y2));
        slc_result ch  = slc_psi1piy_cheb(compute_err, x);
        slc_type   val = ch.x - SLC_TYPE(M_EULER) + v;
        slc_type   err = SLC_TYPE(0.0);
        if (compute_err) {
            err  = ch.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (FABS(v) + SLC_TYPE(M_EULER) + FABS(ch.x));
            err += SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val);
            err *= SLC_TYPE(5.0);
        }
        return slc_result(val, err);
    }
    else {
        /* A+S 6.3.17: direct sum M=50 + precomputed tail */
        slc_type y2  = y * y;
        slc_type p   = SLC_TYPE(0.00019603999466879846570)
                       + y2 * (-SLC_TYPE(3.8426659205114376860e-08)
                       + y2 * ( SLC_TYPE(1.0041592839497643554e-11)
                       - y2 *   SLC_TYPE(2.9516743763500191289e-15)));
        slc_type sum = SLC_TYPE(0.0);
        for (int n = 1; n <= 50; n++) {
            slc_type fn = slc_type(n);
            sum += SLC_TYPE(1.0) / (fn * (fn * fn + y2));
        }
        slc_type v   = y2 * (sum + p);
        slc_type val = -SLC_TYPE(M_EULER) + v;
        slc_type err = compute_err
                       ? SLC_TYPE(SLC_DBL_EPSILON) * (SLC_TYPE(M_EULER) + FABS(v))
                         + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                       : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
}

slc_type slc_sf_psi_1piy(slc_type y) { return slc_sf_psi_1piy_r(false, y).x; }




slc_result slc_sf_psi_int_r   (bool compute_err, int n)             { return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0)); }
slc_type   slc_sf_psi_int     (int n)                               { return slc_sf_psi_int_r(false, n).x; }

slc_result slc_sf_psi_1_int_r (bool compute_err, int n)             { return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0)); }
slc_type   slc_sf_psi_1_int   (int n)                               { return slc_sf_psi_1_int_r(false, n).x; }

slc_result slc_sf_psi_n_r     (bool compute_err, int n, slc_type x) { return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0)); }
slc_type   slc_sf_psi_n       (int n, slc_type x)                   { return slc_sf_psi_n_r(false, n, x).x; }

#endif
