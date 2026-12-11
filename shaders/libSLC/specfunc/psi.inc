#ifndef _SLC_SPECFUNC_PSI_INC_
#define _SLC_SPECFUNC_PSI_INC_

/* Chebyshev eval of psi(x) on (-2, 2); t = 2v-1 where v is the fractional shift into [0,1] */
DEVICE_FUNC slc_result slc_psi_cheb(bool compute_err, slc_type t)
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
    return SLC_RESULT(val, err);
}

/* Chebyshev eval of asymptotic correction for psi(x), |x| >= 2; t = 8/x² - 1 */
DEVICE_FUNC slc_result slc_psi_cheb_a(bool compute_err, slc_type t)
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
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_result slc_sf_psi_r(bool compute_err, slc_type x)
{
    slc_type y = FABS(x);

    if (x == SLC_TYPE(0.0) || x == SLC_TYPE(-1.0) || x == SLC_TYPE(-2.0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (y >= SLC_TYPE(2.0)) {
        slc_type   t  = SLC_TYPE(8.0) / (y * y) - SLC_TYPE(1.0);
        slc_result ch = slc_psi_cheb_a(compute_err, t);
        if (x < SLC_TYPE(0.0)) {
            slc_type s = sin(SLC_TYPE(M_PI) * x);
            slc_type c = cos(SLC_TYPE(M_PI) * x);
            if (FABS(s) < SLC_TYPE(2.0) * SLC_TYPE(SLC_SQRT_DBL_MIN)) {
                return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
            }
            slc_type val = log(y) - SLC_TYPE(0.5) / x + ch.x - SLC_TYPE(M_PI) * c / s;
            slc_type err = compute_err
                           ? SLC_TYPE(M_PI) * y * SLC_TYPE(SLC_DBL_EPSILON) / (s * s)
                             + ch.y + SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                           : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        }
        else {
            slc_type val = log(y) - SLC_TYPE(0.5) / x + ch.x;
            slc_type err = compute_err ? ch.y + SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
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
        return SLC_RESULT(val, err);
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
        return SLC_RESULT(val, err);
    }
    else if (x < SLC_TYPE(1.0)) {
        slc_type   t1  = SLC_TYPE(1.0) / x;
        slc_result ch  = slc_psi_cheb(compute_err, SLC_TYPE(2.0) * x - SLC_TYPE(1.0));
        slc_type   val = -t1 + ch.x;
        slc_type   err = compute_err
                         ? SLC_TYPE(SLC_DBL_EPSILON) * t1 + ch.y + SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                         : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else {
        slc_type   v   = x - SLC_TYPE(1.0);
        slc_result ch  = slc_psi_cheb(compute_err, SLC_TYPE(2.0) * v - SLC_TYPE(1.0));
        slc_type   err = compute_err ? ch.y + SLC_TYPE(SLC_DBL_EPSILON) * FABS(ch.x) : SLC_TYPE(0.0);
        return SLC_RESULT(ch.x, err);
    }
}

DEVICE_FUNC slc_type slc_sf_psi(slc_type x) { return slc_sf_psi_r(false, x).x; }

/* trigamma recurrence + Bernoulli asymptotic for x > 0 */
DEVICE_FUNC slc_result slc_psi1_xg0(bool compute_err, slc_type x)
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
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_result slc_sf_psi_1_r(bool compute_err, slc_type x)
{
    if (x == SLC_TYPE(0.0) || (x < SLC_TYPE(0.0) && x == floor(x))) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (x > SLC_TYPE(0.0)) {
        return slc_psi1_xg0(compute_err, x);
    }
    else if (x > SLC_TYPE(-5.0)) {
        /* A+S 6.4.6: shift to fx = x+M in (0,1], accumulate pole terms */
        int      M   = int(-floor(x));
        slc_type fx  = x + slc_type(M);
        if (fx == SLC_TYPE(0.0)) return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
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
        return SLC_RESULT(val, err);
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
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_type slc_sf_psi_1(slc_type x) { return slc_sf_psi_1_r(false, x).x; }

/* Chebyshev eval of r1py: Re(ψ(1+iy)) + M_EULER − y²/(1+y²) − y²/(2(4+y²)), 1 < y < 10; x=(2y−11)/9 */
DEVICE_FUNC slc_result slc_psi1piy_cheb(bool compute_err, slc_type t)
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
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_result slc_sf_psi_1piy_r(bool compute_err, slc_type y)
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
        return SLC_RESULT(val, err);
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
        return SLC_RESULT(val, err);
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
        return SLC_RESULT(val, err);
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
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_type slc_sf_psi_1piy(slc_type y) { return slc_sf_psi_1piy_r(false, y).x; }




DEVICE_FUNC slc_result slc_sf_psi_int_r(bool compute_err, slc_int_type n)
{
#ifdef SLC_DOUBLE
    slc_type eps = SLC_TYPE(SLC_DBL_EPSILON);
#else
    slc_type eps = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    if (n <= INT(0)) {
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    } else if (n <= INT(100)) {
        const slc_type c[101] = slc_type[101](
            SLC_TYPE(0.0),
            SLC_TYPE(-0.57721566490153286060651209008),
            SLC_TYPE(0.42278433509846713939348790992),
            SLC_TYPE(0.92278433509846713939348790992),
            SLC_TYPE(1.25611766843180047272682124325),
            SLC_TYPE(1.50611766843180047272682124325),
            SLC_TYPE(1.70611766843180047272682124325),
            SLC_TYPE(1.87278433509846713939348790992),
            SLC_TYPE(2.01564147795560999653634505277),
            SLC_TYPE(2.14064147795560999653634505277),
            SLC_TYPE(2.25175258906672110764745616389),
            SLC_TYPE(2.35175258906672110764745616389),
            SLC_TYPE(2.44266167997581201673836525479),
            SLC_TYPE(2.52599501330914535007169858813),
            SLC_TYPE(2.60291809023222227314862166505),
            SLC_TYPE(2.67434666166079370172005023648),
            SLC_TYPE(2.74101332832746036838671690315),
            SLC_TYPE(2.80351332832746036838671690315),
            SLC_TYPE(2.86233685773922507426906984432),
            SLC_TYPE(2.91789241329478062982462539988),
            SLC_TYPE(2.97052399224214905087725697883),
            SLC_TYPE(3.02052399224214905087725697883),
            SLC_TYPE(3.06814303986119666992487602645),
            SLC_TYPE(3.11359758531574212447033057190),
            SLC_TYPE(3.15707584618530734186163491973),
            SLC_TYPE(3.1987425128519740085283015864),
            SLC_TYPE(3.2387425128519740085283015864),
            SLC_TYPE(3.2772040513135124700667631249),
            SLC_TYPE(3.3142410883505495071038001619),
            SLC_TYPE(3.3499553740648352213895144476),
            SLC_TYPE(3.3844381326855248765619282407),
            SLC_TYPE(3.4177714660188582098952615740),
            SLC_TYPE(3.4500295305349872421533260902),
            SLC_TYPE(3.4812795305349872421533260902),
            SLC_TYPE(3.5115825608380175451836291205),
            SLC_TYPE(3.5409943255438998981248055911),
            SLC_TYPE(3.5695657541153284695533770196),
            SLC_TYPE(3.5973435318931062473311547974),
            SLC_TYPE(3.6243705589201332743581818244),
            SLC_TYPE(3.6506863483938174848844976139),
            SLC_TYPE(3.6763273740348431259101386396),
            SLC_TYPE(3.7013273740348431259101386396),
            SLC_TYPE(3.7257176179372821503003825420),
            SLC_TYPE(3.7495271417468059598241920658),
            SLC_TYPE(3.7727829557002943319172153216),
            SLC_TYPE(3.7955102284275670591899425943),
            SLC_TYPE(3.8177324506497892814121648166),
            SLC_TYPE(3.8394715810845718901078169905),
            SLC_TYPE(3.8607481768292527411716467777),
            SLC_TYPE(3.8815815101625860745049801110),
            SLC_TYPE(3.9019896734278921969539597029),
            SLC_TYPE(3.9219896734278921969539597029),
            SLC_TYPE(3.9415975165651470989147440166),
            SLC_TYPE(3.9608282857959163296839747858),
            SLC_TYPE(3.9796962103242182164764276160),
            SLC_TYPE(3.9982147288427367349949461345),
            SLC_TYPE(4.0163965470245549168131279527),
            SLC_TYPE(4.0342536898816977739559850956),
            SLC_TYPE(4.0517975495308205809735289552),
            SLC_TYPE(4.0690389288411654085597358518),
            SLC_TYPE(4.0859880813835382899156680552),
            SLC_TYPE(4.1026547480502049565823347218),
            SLC_TYPE(4.1190481906731557762544658694),
            SLC_TYPE(4.1351772229312202923834981274),
            SLC_TYPE(4.1510502388042361653993711433),
            SLC_TYPE(4.1666752388042361653993711433),
            SLC_TYPE(4.1820598541888515500147557587),
            SLC_TYPE(4.1972113693403667015299072739),
            SLC_TYPE(4.2121367424746950597388624977),
            SLC_TYPE(4.2268426248276362362094507330),
            SLC_TYPE(4.2413353784508246420065521823),
            SLC_TYPE(4.2556210927365389277208378966),
            SLC_TYPE(4.2697055997787924488475984600),
            SLC_TYPE(4.2835944886676813377364873489),
            SLC_TYPE(4.2972931188046676391063503626),
            SLC_TYPE(4.3108066323181811526198638761),
            SLC_TYPE(4.3241399656515144859531972094),
            SLC_TYPE(4.3372978603883565912163551041),
            SLC_TYPE(4.3502848733753695782293421171),
            SLC_TYPE(4.3631053861958823987421626300),
            SLC_TYPE(4.3757636140439836645649474401),
            SLC_TYPE(4.3882636140439836645649474401),
            SLC_TYPE(4.4006092930563293435772931191),
            SLC_TYPE(4.4128044150075488557724150703),
            SLC_TYPE(4.4248526077786331931218126607),
            SLC_TYPE(4.4367573696833950978837174226),
            SLC_TYPE(4.4485220755657480390601880108),
            SLC_TYPE(4.4601499825424922251066996387),
            SLC_TYPE(4.4716442354160554434975042364),
            SLC_TYPE(4.4830078717796918071338678728),
            SLC_TYPE(4.4942438268358715824147667492),
            SLC_TYPE(4.5053549379469826935258778603),
            SLC_TYPE(4.5163439489359936825368668713),
            SLC_TYPE(4.5272135141533849868846929582),
            SLC_TYPE(4.5379662023254279976373811303),
            SLC_TYPE(4.5486045001977684231692960239),
            SLC_TYPE(4.5591308159872421073798223397),
            SLC_TYPE(4.5695474826539087740464890064),
            SLC_TYPE(4.5798567610044242379640147796),
            SLC_TYPE(4.5900608426370772991885045755),
            SLC_TYPE(4.6001618527380874001986055856)
        );
        slc_type val = c[n];
        slc_type err = compute_err ? eps * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else {
        /* Abramowitz+Stegun 6.3.18 */
        slc_type ln_n = log(slc_type(n));
        slc_type rn   = SLC_TYPE(1.0) / slc_type(n);
        slc_type ni2  = rn * rn;
        slc_type ser  = ni2 * (SLC_TYPE(-1.0/12.0) + ni2 * (SLC_TYPE(1.0/120.0) + ni2 * (SLC_TYPE(-1.0/252.0) + ni2 * SLC_TYPE(1.0/240.0))));
        slc_type val  = ln_n - SLC_TYPE(0.5) * rn + ser;
        slc_type err  = compute_err
            ? eps * (FABS(ln_n) + FABS(SLC_TYPE(0.5) * rn) + FABS(ser)) + eps * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}
DEVICE_FUNC slc_type slc_sf_psi_int(slc_int_type n) { return slc_sf_psi_int_r(false, n).x; }

DEVICE_FUNC slc_result slc_sf_psi_1_int_r(bool compute_err, slc_int_type n)
{
#ifdef SLC_DOUBLE
    slc_type eps = SLC_TYPE(SLC_DBL_EPSILON);
#else
    slc_type eps = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    if (n <= INT(0)) {
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    } else if (n <= INT(100)) {
        const slc_type c[101] = slc_type[101](
            SLC_TYPE(0.0),
            SLC_TYPE(1.6449340668482264364724151666),  /* pi^2/6 */
            SLC_TYPE(0.644934066848226436472415),
            SLC_TYPE(0.394934066848226436472415),
            SLC_TYPE(0.2838229557371153253613041),
            SLC_TYPE(0.2213229557371153253613041),
            SLC_TYPE(0.1813229557371153253613041),
            SLC_TYPE(0.1535451779593375475835263),
            SLC_TYPE(0.1331370146940314251345467),
            SLC_TYPE(0.1175120146940314251345467),
            SLC_TYPE(0.1051663356816857461222010),
            SLC_TYPE(0.0951663356816857461222010),
            SLC_TYPE(0.0869018728717683907503002),
            SLC_TYPE(0.0799574284273239463058557),
            SLC_TYPE(0.0740402686640103368384001),
            SLC_TYPE(0.0689382278476838062261552),
            SLC_TYPE(0.0644937834032393617817108),
            SLC_TYPE(0.0605875334032393617817108),
            SLC_TYPE(0.0571273257907826143768665),
            SLC_TYPE(0.0540409060376961946237801),
            SLC_TYPE(0.0512708229352031198315363),
            SLC_TYPE(0.0487708229352031198315363),
            SLC_TYPE(0.0465032492390579951149830),
            SLC_TYPE(0.0444371335365786562720078),
            SLC_TYPE(0.0425467743683366902984728),
            SLC_TYPE(0.0408106632572255791873617),
            SLC_TYPE(0.0392106632572255791873617),
            SLC_TYPE(0.0377313733163971768204978),
            SLC_TYPE(0.0363596312039143235969038),
            SLC_TYPE(0.0350841209998326909438426),
            SLC_TYPE(0.0338950603577399442137594),
            SLC_TYPE(0.0327839492466288331026483),
            SLC_TYPE(0.0317433665203020901265817),
            SLC_TYPE(0.03076680402030209012658168),
            SLC_TYPE(0.02984853037475571730748159),
            SLC_TYPE(0.02898347847164153045627052),
            SLC_TYPE(0.02816715194102928555831133),
            SLC_TYPE(0.02739554700275768062003973),
            SLC_TYPE(0.02666508681283803124093089),
            SLC_TYPE(0.02597256603721476254286995),
            SLC_TYPE(0.02531510384129102815759710),
            SLC_TYPE(0.02469010384129102815759710),
            SLC_TYPE(0.02409521984367056414807896),
            SLC_TYPE(0.02352832641963428296894063),
            SLC_TYPE(0.02298749353699501850166102),
            SLC_TYPE(0.02247096461137518379091722),
            SLC_TYPE(0.02197713745088135663042339),
            SLC_TYPE(0.02150454765882086513703965),
            SLC_TYPE(0.02105185413233829383780923),
            SLC_TYPE(0.02061782635456051606003145),
            SLC_TYPE(0.02020133322669712580597065),
            SLC_TYPE(0.01980133322669712580597065),
            SLC_TYPE(0.01941686571420193164987683),
            SLC_TYPE(0.01904704322899483105816086),
            SLC_TYPE(0.01869104465298913508094477),
            SLC_TYPE(0.01834810912486842177504628),
            SLC_TYPE(0.01801753061247172756017024),
            SLC_TYPE(0.01769865306145131939690494),
            SLC_TYPE(0.01739086605006319997554452),
            SLC_TYPE(0.01709360088954001329302371),
            SLC_TYPE(0.01680632711763538818529605),
            SLC_TYPE(0.01652854933985761040751827),
            SLC_TYPE(0.01625980437882562975715546),
            SLC_TYPE(0.01599965869724394401313881),
            SLC_TYPE(0.01574770606433893015574400),
            SLC_TYPE(0.01550356543933893015574400),
            SLC_TYPE(0.01526687904880638577704578),
            SLC_TYPE(0.01503731063741979257227076),
            SLC_TYPE(0.01481454387422086185273411),
            SLC_TYPE(0.01459828089844231513993134),
            SLC_TYPE(0.01438824099085987447620523),
            SLC_TYPE(0.01418415935820681325171544),
            SLC_TYPE(0.01398578601958352422176106),
            SLC_TYPE(0.01379288478501562298719316),
            SLC_TYPE(0.01360523231738567365335942),
            SLC_TYPE(0.01342261726990576130858221),
            SLC_TYPE(0.01324483949212798353080444),
            SLC_TYPE(0.01307170929822216635628920),
            SLC_TYPE(0.01290304679189732236910755),
            SLC_TYPE(0.01273868124291638877278934),
            SLC_TYPE(0.01257845051066194236996928),
            SLC_TYPE(0.01242220051066194236996928),
            SLC_TYPE(0.01226978472038606978956995),
            SLC_TYPE(0.01212106372098095378719041),
            SLC_TYPE(0.01197590477193174490346273),
            SLC_TYPE(0.01183418141592267460867815),
            SLC_TYPE(0.01169577311142440471248438),
            SLC_TYPE(0.01156056489076458859566448),
            SLC_TYPE(0.01142844704164317229232189),
            SLC_TYPE(0.01129931481023821361463594),
            SLC_TYPE(0.01117306812421372175754719),
            SLC_TYPE(0.01104961133409026496742374),
            SLC_TYPE(0.01092885297157366069257770),
            SLC_TYPE(0.01081070552355853781923177),
            SLC_TYPE(0.01069508522063334415522437),
            SLC_TYPE(0.01058191183901270133041676),
            SLC_TYPE(0.01047110851491297833872701),
            SLC_TYPE(0.01036260157046853389428257),
            SLC_TYPE(0.01025632035036012704977199),
            SLC_TYPE(0.01015219706839427948625679),
            SLC_TYPE(0.01005016666333357139524567)
        );
        slc_type val = c[n];
        slc_type err = compute_err ? eps * val : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else {
        /* Abramowitz+Stegun 6.4.12 */
        slc_type rn  = SLC_TYPE(1.0) / slc_type(n);
        slc_type ni2 = rn * rn;
        slc_type ser = ni2 * ni2 * (SLC_TYPE(-1.0/30.0) + ni2 * (SLC_TYPE(1.0/42.0) + ni2 * SLC_TYPE(-1.0/30.0)));
        slc_type val = (SLC_TYPE(1.0) + SLC_TYPE(0.5) * rn + ni2 * SLC_TYPE(1.0/6.0) + ser) * rn;
        slc_type err = compute_err ? eps * val : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}
DEVICE_FUNC slc_type slc_sf_psi_1_int(slc_int_type n) { return slc_sf_psi_1_int_r(false, n).x; }

DEVICE_FUNC slc_result slc_sf_psi_n_r     (bool compute_err, slc_int_type n, slc_type x) { return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0)); }
DEVICE_FUNC slc_type   slc_sf_psi_n       (slc_int_type n, slc_type x)                   { return slc_sf_psi_n_r(false, n, x).x; }

#endif
