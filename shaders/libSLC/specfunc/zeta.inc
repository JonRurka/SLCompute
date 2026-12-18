#ifndef _SLC_SPECFUNC_ZETA_INC_
#define _SLC_SPECFUNC_ZETA_INC_

/* s in [0,1): 14-term fit, t = 2s-1; yields c(t), caller divides by (s-1) */
DEVICE_FUNC slc_result slc_zeta_cheb_xlt1(bool compute_err, slc_type t)
{
    const slc_type c[14] = slc_type[14](
        SLC_TYPE( 1.48018677156931561235192914649),
        SLC_TYPE( 0.25012062539889426471999938167),
        SLC_TYPE( 0.00991137502135360774243761467),
        SLC_TYPE(-0.00012084759656676410329833091),
        SLC_TYPE(-4.7585866367662556504652535281e-06),
        SLC_TYPE( 2.2229946694466391855561441361e-07),
        SLC_TYPE(-2.2237496498030257121309056582e-09),
        SLC_TYPE(-1.0173226513229028319420799028e-10),
        SLC_TYPE( 4.3756643450424558284466248449e-12),
        SLC_TYPE(-6.2229632593100551465504090814e-14),
        SLC_TYPE(-6.6116201003272207115277520305e-16),
        SLC_TYPE( 4.9477279533373912324518463830e-17),
        SLC_TYPE(-1.0429819093456189719660003522e-18),
        SLC_TYPE( 6.9925216166580021051464412040e-21)
    );

    slc_type y2 = SLC_TYPE(2.0) * t;
    slc_type d  = SLC_TYPE(0.0);
    slc_type dd = SLC_TYPE(0.0);
    slc_type e  = SLC_TYPE(0.0);

    for (int j = 13; j >= 1; j--) {
        slc_type tmp = d;
        d  = y2*d - dd + c[j];
        dd = tmp;
        if (compute_err) e += FABS(d);
    }

    slc_type val = t*d - dd + SLC_TYPE(0.5)*c[0];
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * e + FABS(c[8]) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
/* s in (1,20] or reflected s<0: 30-term fit, x = (2s-21)/19 or (-19-2s)/19 */
DEVICE_FUNC slc_result slc_zeta_cheb_xgt1(bool compute_err, slc_type x)
{
    const slc_type c[30] = slc_type[30](
        SLC_TYPE( 19.3918515726724119415911269006),
        SLC_TYPE(  9.1525329692510756181581271500),
        SLC_TYPE(  0.2427897658867379985365270155),
        SLC_TYPE( -0.1339000688262027338316641329),
        SLC_TYPE(  0.0577827064065028595578410202),
        SLC_TYPE( -0.0187625983754002298566409700),
        SLC_TYPE(  0.0039403014258320354840823803),
        SLC_TYPE( -0.0000581508273158127963598882),
        SLC_TYPE( -0.0003756148907214820704594549),
        SLC_TYPE(  0.0001892530548109214349092999),
        SLC_TYPE( -0.0000549032199695513496115090),
        SLC_TYPE(  8.7086484008939038610413331863e-06),
        SLC_TYPE(  6.4609477924811889068410083425e-07),
        SLC_TYPE( -9.6749773915059089205835337136e-07),
        SLC_TYPE(  3.6585400766767257736982342461e-07),
        SLC_TYPE( -8.4592516427275164351876072573e-08),
        SLC_TYPE(  9.9956786144497936572288988883e-09),
        SLC_TYPE(  1.4260036420951118112457144842e-09),
        SLC_TYPE( -1.1761968823382879195380320948e-09),
        SLC_TYPE(  3.7114575899785204664648987295e-10),
        SLC_TYPE( -7.4756855194210961661210215325e-11),
        SLC_TYPE(  7.8536934209183700456512982968e-12),
        SLC_TYPE(  9.9827182259685539619810406271e-13),
        SLC_TYPE( -7.5276687030192221587850302453e-13),
        SLC_TYPE(  2.1955026393964279988917878654e-13),
        SLC_TYPE( -4.1934859852834647427576319246e-14),
        SLC_TYPE(  4.6341149635933550715779074274e-15),
        SLC_TYPE(  2.3742488509048340106830309402e-16),
        SLC_TYPE( -2.7276516388124786119323824391e-16),
        SLC_TYPE(  7.8473570134636044722154797225e-17)
    );

    slc_type y2 = SLC_TYPE(2.0) * x;
    slc_type d  = SLC_TYPE(0.0);
    slc_type dd = SLC_TYPE(0.0);
    slc_type e  = SLC_TYPE(0.0);

    for (int j = 29; j >= 1; j--) {
        slc_type tmp = d;
        d  = y2*d - dd + c[j];
        dd = tmp;
        if (compute_err) e += FABS(d);
    }

    slc_type val = x*d - dd + SLC_TYPE(0.5)*c[0];
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * e + FABS(c[17]) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* ln(ζ(s)−1−2^(−s)) for s in (5,15); t = (s−10)/5 */
DEVICE_FUNC slc_result slc_zetam1_cheb_inter(bool compute_err, slc_type t)
{
    const slc_type c[24] = slc_type[24](
        SLC_TYPE(-21.7509435653088483422022339374),
        SLC_TYPE( -5.63036877698121782876372020472),
        SLC_TYPE(  0.0528041358684229425504861579635),
        SLC_TYPE( -0.0156381809179670789342700883562),
        SLC_TYPE(  0.00408218474372355881195080781927),
        SLC_TYPE( -0.0010264867349474874045036628282),
        SLC_TYPE(  0.000260469880409886900143834962387),
        SLC_TYPE( -0.0000676175847209968878098566819447),
        SLC_TYPE(  0.0000179284472587833525426660171124),
        SLC_TYPE( -4.83238651318556188834107605116e-06),
        SLC_TYPE(  1.31913788964999288471371329447e-06),
        SLC_TYPE( -3.63760500656329972578222188542e-07),
        SLC_TYPE(  1.01146847513194744989748396574e-07),
        SLC_TYPE( -2.83215225141806501619105289509e-08),
        SLC_TYPE(  7.97733710252021423361012829496e-09),
        SLC_TYPE( -2.25850168553956886676250696891e-09),
        SLC_TYPE(  6.42269392950164306086395744145e-10),
        SLC_TYPE( -1.83363861846127284505060843614e-10),
        SLC_TYPE(  5.25309763895283179960368072104e-11),
        SLC_TYPE( -1.50958687042589821074710575446e-11),
        SLC_TYPE(  4.34997545516049244697776942981e-12),
        SLC_TYPE( -1.25597782748190416118082322061e-12),
        SLC_TYPE(  3.61280740072222650030134104162e-13),
        SLC_TYPE( -9.66437239205745207188920348801e-14)
    );

    slc_type y2 = SLC_TYPE(2.0) * t;
    slc_type d  = SLC_TYPE(0.0);
    slc_type dd = SLC_TYPE(0.0);
    slc_type e  = SLC_TYPE(0.0);

    for (int j = 23; j >= 1; j--) {
        slc_type tmp = d;
        d  = y2*d - dd + c[j];
        dd = tmp;
        if (compute_err) e += FABS(d);
    }

    slc_type val = t*d - dd + SLC_TYPE(0.5)*c[0];
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * e + FABS(c[12]) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}


DEVICE_FUNC slc_result slc_sf_zeta_r(bool compute_err, slc_type s)
{
    if (s == SLC_TYPE(1.0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (s >= SLC_TYPE(0.0)) {
        if (s < SLC_TYPE(1.0)) {
            slc_result ch  = slc_zeta_cheb_xlt1(compute_err, SLC_TYPE(2.0)*s - SLC_TYPE(1.0));
            slc_type   val = ch.x / (s - SLC_TYPE(1.0));
            slc_type   err = compute_err
                             ? ch.y / FABS(s - SLC_TYPE(1.0)) + SLC_TYPE(SLC_EPSILON) * FABS(val)
                             : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        }
        else if (s <= SLC_TYPE(20.0)) {
            slc_type   x   = (SLC_TYPE(2.0)*s - SLC_TYPE(21.0)) / SLC_TYPE(19.0);
            slc_result ch  = slc_zeta_cheb_xgt1(compute_err, x);
            slc_type   val = ch.x / (s - SLC_TYPE(1.0));
            slc_type   err = compute_err
                             ? ch.y / (s - SLC_TYPE(1.0)) + SLC_TYPE(SLC_EPSILON) * FABS(val)
                             : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        }
        else {
            /* Euler product through first four primes */
            slc_type f2  = SLC_TYPE(1.0) - pow(SLC_TYPE(2.0), -s);
            slc_type f3  = SLC_TYPE(1.0) - pow(SLC_TYPE(3.0), -s);
            slc_type f5  = SLC_TYPE(1.0) - pow(SLC_TYPE(5.0), -s);
            slc_type f7  = SLC_TYPE(1.0) - pow(SLC_TYPE(7.0), -s);
            slc_type val = SLC_TYPE(1.0) / (f2*f3*f5*f7);
            slc_type err = compute_err ? SLC_TYPE(3.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        }
    }
    else {
        /* A+S 23.2.5 reflection: ζ(s) = (2π)^s Γ(1−s) sin(πs/2)/π · ζ(1−s) */

        /* ζ(1−s) via riemann_zeta1ms_slt0 */
        slc_type zoms_val, zoms_err;
        if (s > SLC_TYPE(-19.0)) {
            slc_type   x = (SLC_TYPE(-19.0) - SLC_TYPE(2.0)*s) / SLC_TYPE(19.0);
            slc_result ch = slc_zeta_cheb_xgt1(compute_err, x);
            zoms_val = ch.x / (-s);
            zoms_err = compute_err ? ch.y / (-s) + SLC_TYPE(SLC_EPSILON) * FABS(zoms_val) : SLC_TYPE(0.0);
        }
        else {
            slc_type sm1 = SLC_TYPE(1.0) - s;
            slc_type f2  = SLC_TYPE(1.0) - pow(SLC_TYPE(2.0), -sm1);
            slc_type f3  = SLC_TYPE(1.0) - pow(SLC_TYPE(3.0), -sm1);
            slc_type f5  = SLC_TYPE(1.0) - pow(SLC_TYPE(5.0), -sm1);
            slc_type f7  = SLC_TYPE(1.0) - pow(SLC_TYPE(7.0), -sm1);
            zoms_val = SLC_TYPE(1.0) / (f2*f3*f5*f7);
            zoms_err = compute_err ? SLC_TYPE(3.0) * SLC_TYPE(SLC_EPSILON) * FABS(zoms_val) : SLC_TYPE(0.0);
        }

        /* sin(πs/2)/π; zero at negative even integers (trivial zeros of ζ) */
        slc_type sin_term = FMOD(s, SLC_TYPE(2.0)) == SLC_TYPE(0.0)
                            ? SLC_TYPE(0.0)
                            : sin(SLC_TYPE(0.5) * SLC_TYPE(M_PI) * FMOD(s, SLC_TYPE(4.0))) / SLC_TYPE(M_PI);

        if (sin_term == SLC_TYPE(0.0)) {
            return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
        }
        else if (s > SLC_TYPE(-170.0)) {
            /* precomputed (2π)^(10n) to avoid digit loss in pow(2π, s) for large |s| */
            const slc_type twopi_pow[18] = slc_type[18](
                SLC_TYPE(1.0),
                SLC_TYPE(9.589560061550901348e+07),
                SLC_TYPE(9.195966217409212684e+15),
                SLC_TYPE(8.818527036583869903e+23),
                SLC_TYPE(8.456579467173150313e+31),
                SLC_TYPE(8.109487671573504384e+39),
                SLC_TYPE(7.776641909496069036e+47),
                SLC_TYPE(7.457457466828644277e+55),
                SLC_TYPE(7.151373628461452286e+63),
                SLC_TYPE(6.857852693272229709e+71),
                SLC_TYPE(6.576379029540265771e+79),
                SLC_TYPE(6.306458169130020789e+87),
                SLC_TYPE(6.047615938853066678e+95),
                SLC_TYPE(5.799397627482402614e+103),
                SLC_TYPE(5.561367186955830005e+111),
                SLC_TYPE(5.333106466365131227e+119),
                SLC_TYPE(5.114214477385391780e+127),
                SLC_TYPE(4.904306689854036836e+135)
            );
            int      n   = INT(floor((-s) / SLC_TYPE(10.0)));
            slc_type fs  = s + SLC_TYPE(10.0) * slc_type(n);
            slc_type p   = pow(SLC_TYPE(2.0) * SLC_TYPE(M_PI), fs) / twopi_pow[n];

            slc_result g;
            if (!compute_err) {
#if USL_OPENCL
                slc_result g = slc_sf_gamma_r(compute_err, true, SLC_TYPE(1.0) - s);
#else
                slc_result g = slc_sf_gamma_r(compute_err, false, SLC_TYPE(1.0) - s);
#endif
            }
            else {
                slc_result g = slc_sf_gamma_r(compute_err, false, SLC_TYPE(1.0) - s);
            }

            slc_type val = p * g.x * sin_term * zoms_val;
            slc_type err = SLC_TYPE(0.0);
            if (compute_err) {
                err  = FABS(p * g.x * sin_term) * zoms_err;
                err += FABS(p * sin_term * zoms_val) * g.y;
                err += SLC_TYPE(SLC_EPSILON) * (FABS(s) + SLC_TYPE(2.0)) * FABS(val);
            }
            return SLC_RESULT(val, err);
        }
        else {
            return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
        }
    }
}

DEVICE_FUNC slc_type slc_sf_zeta(slc_type s) { return slc_sf_zeta_r(false, s).x; }



DEVICE_FUNC slc_result slc_sf_zetam1_r(bool compute_err, slc_type s)
{
    if (s <= SLC_TYPE(5.0)) {
        slc_result z   = slc_sf_zeta_r(compute_err, s);
        return SLC_RESULT(z.x - SLC_TYPE(1.0), z.y);
    }
    else if (s < SLC_TYPE(15.0)) {
        slc_type   t   = (s - SLC_TYPE(10.0)) / SLC_TYPE(5.0);
        slc_result ch  = slc_zetam1_cheb_inter(compute_err, t);
        slc_type   val = exp(ch.x) + pow(SLC_TYPE(2.0), -s);
        slc_type   err = compute_err ? (ch.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON)) * val : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else {
        /* ζ(s)−1 = ζ(s)·(1−1/ζ(s)); expand numerator via prime powers 2..13 */
        slc_type a = pow(SLC_TYPE( 2.0), -s);
        slc_type b = pow(SLC_TYPE( 3.0), -s);
        slc_type c = pow(SLC_TYPE( 5.0), -s);
        slc_type d = pow(SLC_TYPE( 7.0), -s);
        slc_type e = pow(SLC_TYPE(11.0), -s);
        slc_type f = pow(SLC_TYPE(13.0), -s);
        slc_type t1   = a + b + c + d + e + f;
        slc_type t2   = a*(b+c+d+e+f) + b*(c+d+e+f) + c*(d+e+f) + d*(e+f) + e*f;
        slc_type numt = t1 - t2;
        slc_type zeta = SLC_TYPE(1.0) / ((SLC_TYPE(1.0)-a)*(SLC_TYPE(1.0)-b)*(SLC_TYPE(1.0)-c)
                                        *(SLC_TYPE(1.0)-d)*(SLC_TYPE(1.0)-e)*(SLC_TYPE(1.0)-f));
        slc_type val  = numt * zeta;
        slc_type err  = compute_err
                        ? (SLC_TYPE(15.0)/s + SLC_TYPE(1.0)) * SLC_TYPE(6.0) * SLC_TYPE(SLC_EPSILON) * val
                        : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_type slc_sf_zetam1(slc_type s) { return slc_sf_zetam1_r(false, s).x; }

DEVICE_FUNC slc_result slc_sf_eta_r(bool compute_err, slc_type s)
{
    if (s > SLC_TYPE(100.0)) {
        slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) : SLC_TYPE(0.0);
        return SLC_RESULT(SLC_TYPE(1.0), err);
    }
    else if (FABS(s - SLC_TYPE(1.0)) < SLC_TYPE(10.0) * SLC_TYPE(SLC_ROOT5_DBL_EPSILON)) {
        /* Taylor series around s=1; η(1) = ln2 */
        slc_type del = s - SLC_TYPE(1.0);
        slc_type c0  = SLC_TYPE(M_LN2);
        slc_type c1  = SLC_TYPE(M_LN2) * (SLC_TYPE(M_EULER) - SLC_TYPE(0.5) * SLC_TYPE(M_LN2));
        slc_type c2  = SLC_TYPE(-0.0326862962794492996);
        slc_type c3  = SLC_TYPE( 0.0015689917054155150);
        slc_type c4  = SLC_TYPE( 0.00074987242112047532);
        slc_type val = c0 + del * (c1 + del * (c2 + del * (c3 + del * c4)));
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else {
        /* η(s) = (1 − 2^(1−s)) · ζ(s) */
        slc_type   p_val = exp((SLC_TYPE(1.0) - s) * SLC_TYPE(M_LN2));
        slc_type   p_err = SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(p_val);
        slc_result z     = slc_sf_zeta_r(compute_err, s);
        slc_type   val   = (SLC_TYPE(1.0) - p_val) * z.x;
        slc_type   err   = compute_err
                           ? FABS(p_err * SLC_TYPE(M_LN2) * (SLC_TYPE(1.0) - s) * z.x)
                             + z.y * FABS(p_val)
                             + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val)
                           : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_type slc_sf_eta(slc_type s) { return slc_sf_eta_r(false, s).x; }

/* Table size constants.
 * zeta_neg values grow factorially; zeta(-65) ≈ -3.45e38 overflows float32
 * (FLT_MAX ≈ 3.40e38) but zeta(-63) ≈ 3.27e36 fits, so float NMAX = 63.
 * eta_neg values are similar in magnitude; same threshold applies.
 * The positive-integer tables all lie in (-2, 2) so no float truncation needed. */
#ifdef SLC_DOUBLE
#  define ZETA_NEG_TABLE_NMAX    99
#  define ETA_NEG_TABLE_NMAX     99
#else
/* zeta(-65) ≈ -3.45e38 > FLT_MAX; last safe entry is zeta(-63) ≈ 3.27e36 */
#  define ZETA_NEG_TABLE_NMAX    63
/* eta(-51)  ≈ -4.36e40 > FLT_MAX; last safe entry is eta(-49)  ≈ 1.69e38 */
#  define ETA_NEG_TABLE_NMAX     49
#endif
#define ZETA_POS_TABLE_NMAX     100
#define ETA_POS_TABLE_NMAX      100

/* zeta(n) for odd negative n; index = -(n+1)/2 (n=-1→0, n=-3→1, ...) */
DEVICE_FUNC slc_type slc_sf_zeta_neg_int_lookup(slc_int_type n)
{
#ifdef SLC_DOUBLE
    const slc_type table[50] = slc_type[50](
        SLC_TYPE(-0.083333333333333333333333333333),  /* zeta(-1)  */
        SLC_TYPE( 0.008333333333333333333333333333),  /* zeta(-3)  */
        SLC_TYPE(-0.003968253968253968253968253968),  /* zeta(-5)  */
        SLC_TYPE( 0.004166666666666666666666666667),  /* zeta(-7)  */
        SLC_TYPE(-0.007575757575757575757575757576),  /* zeta(-9)  */
        SLC_TYPE( 0.021092796092796092796092796093),  /* zeta(-11) */
        SLC_TYPE(-0.083333333333333333333333333333),  /* zeta(-13) */
        SLC_TYPE( 0.44325980392156862745098039216),   /* zeta(-15) */
        SLC_TYPE(-3.05395433027011974380395433027),   /* zeta(-17) */
        SLC_TYPE( 26.4562121212121212121212121212),   /* zeta(-19) */
        SLC_TYPE(-281.460144927536231884057971014),   /* zeta(-21) */
        SLC_TYPE( 3607.5105463980463980463980464),    /* zeta(-23) */
        SLC_TYPE(-54827.583333333333333333333333),    /* zeta(-25) */
        SLC_TYPE( 974936.82385057471264367816092),    /* zeta(-27) */
        SLC_TYPE(-2.0052695796688078946143462272e+07),/* zeta(-29) */
        SLC_TYPE( 4.7238486772162990196078431373e+08),/* zeta(-31) */
        SLC_TYPE(-1.2635724795916666666666666667e+10),/* zeta(-33) */
        SLC_TYPE( 3.8087931125245368811553022079e+11),/* zeta(-35) */
        SLC_TYPE(-1.2850850499305083333333333333e+13),/* zeta(-37) */
        SLC_TYPE( 4.8241448354850170371581670362e+14),/* zeta(-39) */
        SLC_TYPE(-2.0040310656516252738108421663e+16),/* zeta(-41) */
        SLC_TYPE( 9.1677436031953307756992753623e+17),/* zeta(-43) */
        SLC_TYPE(-4.5979888343656503490437943262e+19),/* zeta(-45) */
        SLC_TYPE( 2.5180471921451095697089023320e+21),/* zeta(-47) */
        SLC_TYPE(-1.5001733492153928733711440151e+23),/* zeta(-49) */
        SLC_TYPE( 9.6899578874635940656497942895e+24),/* zeta(-51) */
        SLC_TYPE(-6.7645882379292820990945242302e+26),/* zeta(-53) */
        SLC_TYPE( 5.0890659468662289689766332916e+28),/* zeta(-55) */
        SLC_TYPE(-4.1147288792557978697665486068e+30),/* zeta(-57) */
        SLC_TYPE( 3.5666582095375556109684574609e+32),/* zeta(-59) */
        SLC_TYPE(-3.3066089876577576725680214670e+34),/* zeta(-61) */
        SLC_TYPE( 3.2715634236478716264211227016e+36),/* zeta(-63) */
        SLC_TYPE(-3.4473782558278053878256455080e+38),/* zeta(-65) */
        SLC_TYPE( 3.8614279832705258893092720200e+40),/* zeta(-67) */
        SLC_TYPE(-4.5892974432454332168863989006e+42),/* zeta(-69) */
        SLC_TYPE( 5.7775386342770431824884825688e+44),/* zeta(-71) */
        SLC_TYPE(-7.6919858759507135167410075972e+46),/* zeta(-73) */
        SLC_TYPE( 1.0813635449971654696354033351e+49),/* zeta(-75) */
        SLC_TYPE(-1.6029364522008965406067102346e+51),/* zeta(-77) */
        SLC_TYPE( 2.5019479041560462843656661499e+53),/* zeta(-79) */
        SLC_TYPE(-4.1067052335810212479752045004e+55),/* zeta(-81) */
        SLC_TYPE( 7.0798774408494580617452972433e+57),/* zeta(-83) */
        SLC_TYPE(-1.2804546887939508790190849756e+60),/* zeta(-85) */
        SLC_TYPE( 2.4267340392333524078020892067e+62),/* zeta(-87) */
        SLC_TYPE(-4.8143218874045769355129570066e+64),/* zeta(-89) */
        SLC_TYPE( 9.9875574175727530680652777408e+66),/* zeta(-91) */
        SLC_TYPE(-2.1645634868435185631335136160e+69),/* zeta(-93) */
        SLC_TYPE( 4.8962327039620553206849224516e+71),/* zeta(-95) */
        SLC_TYPE(-1.1549023923963519663954271692e+74),/* zeta(-97) */
        SLC_TYPE( 2.8382249570693706959264156336e+76) /* zeta(-99) */
    );
#else
    /* float: zeta(-65) ≈ -3.45e38 > FLT_MAX; table covers only n=-1..-63 */
    const slc_type table[32] = slc_type[32](
        SLC_TYPE(-0.083333333333333333333333333333),  /* zeta(-1)  */
        SLC_TYPE( 0.008333333333333333333333333333),  /* zeta(-3)  */
        SLC_TYPE(-0.003968253968253968253968253968),  /* zeta(-5)  */
        SLC_TYPE( 0.004166666666666666666666666667),  /* zeta(-7)  */
        SLC_TYPE(-0.007575757575757575757575757576),  /* zeta(-9)  */
        SLC_TYPE( 0.021092796092796092796092796093),  /* zeta(-11) */
        SLC_TYPE(-0.083333333333333333333333333333),  /* zeta(-13) */
        SLC_TYPE( 0.44325980392156862745098039216),   /* zeta(-15) */
        SLC_TYPE(-3.05395433027011974380395433027),   /* zeta(-17) */
        SLC_TYPE( 26.4562121212121212121212121212),   /* zeta(-19) */
        SLC_TYPE(-281.460144927536231884057971014),   /* zeta(-21) */
        SLC_TYPE( 3607.5105463980463980463980464),    /* zeta(-23) */
        SLC_TYPE(-54827.583333333333333333333333),    /* zeta(-25) */
        SLC_TYPE( 974936.82385057471264367816092),    /* zeta(-27) */
        SLC_TYPE(-2.0052695796688078946143462272e+07),/* zeta(-29) */
        SLC_TYPE( 4.7238486772162990196078431373e+08),/* zeta(-31) */
        SLC_TYPE(-1.2635724795916666666666666667e+10),/* zeta(-33) */
        SLC_TYPE( 3.8087931125245368811553022079e+11),/* zeta(-35) */
        SLC_TYPE(-1.2850850499305083333333333333e+13),/* zeta(-37) */
        SLC_TYPE( 4.8241448354850170371581670362e+14),/* zeta(-39) */
        SLC_TYPE(-2.0040310656516252738108421663e+16),/* zeta(-41) */
        SLC_TYPE( 9.1677436031953307756992753623e+17),/* zeta(-43) */
        SLC_TYPE(-4.5979888343656503490437943262e+19),/* zeta(-45) */
        SLC_TYPE( 2.5180471921451095697089023320e+21),/* zeta(-47) */
        SLC_TYPE(-1.5001733492153928733711440151e+23),/* zeta(-49) */
        SLC_TYPE( 9.6899578874635940656497942895e+24),/* zeta(-51) */
        SLC_TYPE(-6.7645882379292820990945242302e+26),/* zeta(-53) */
        SLC_TYPE( 5.0890659468662289689766332916e+28),/* zeta(-55) */
        SLC_TYPE(-4.1147288792557978697665486068e+30),/* zeta(-57) */
        SLC_TYPE( 3.5666582095375556109684574609e+32),/* zeta(-59) */
        SLC_TYPE(-3.3066089876577576725680214670e+34),/* zeta(-61) */
        SLC_TYPE( 3.2715634236478716264211227016e+36) /* zeta(-63) */
    );
#endif
    return table[-(n + 1) / 2];
}

/* zeta(n)-1 for n=0..ZETA_POS_TABLE_NMAX; index = n.
 * All values lie in [-1.5, 0.645] so no float overflow; single table for both modes. */
DEVICE_FUNC slc_type slc_sf_zetam1_pos_int_lookup(slc_int_type n)
{
    const slc_type table[101] = slc_type[101](
        SLC_TYPE(-1.5),                               /* zeta(0)  -1 */
        SLC_TYPE( 0.0),                               /* zeta(1)  -1 (pole) */
        SLC_TYPE( 0.644934066848226436472415166646),   /* zeta(2)  -1 */
        SLC_TYPE( 0.202056903159594285399738161511),   /* zeta(3)  -1 */
        SLC_TYPE( 0.082323233711138191516003696541),   /* zeta(4)  -1 */
        SLC_TYPE( 0.036927755143369926331365486457),   /* zeta(5)  -1 */
        SLC_TYPE( 0.017343061984449139714517929790),   /* zeta(6)  -1 */
        SLC_TYPE( 0.008349277381922826839797549849),   /* zeta(7)  -1 */
        SLC_TYPE( 0.004077356197944339378685238508),   /* zeta(8)  -1 */
        SLC_TYPE( 0.002008392826082214417852769232),   /* zeta(9)  -1 */
        SLC_TYPE( 0.000994575127818085337145958900),   /* zeta(10) -1 */
        SLC_TYPE( 0.000494188604119464558702282526),   /* zeta(11) -1 */
        SLC_TYPE( 0.000246086553308048298637998047),   /* zeta(12) -1 */
        SLC_TYPE( 0.000122713347578489146751836526),   /* zeta(13) -1 */
        SLC_TYPE( 0.000061248135058704829258545105),   /* zeta(14) -1 */
        SLC_TYPE( 0.000030588236307020493551728510),   /* zeta(15) -1 */
        SLC_TYPE( 0.000015282259408651871732571487),   /* zeta(16) -1 */
        SLC_TYPE( 7.6371976378997622736002935630e-6),  /* zeta(17) -1 */
        SLC_TYPE( 3.8172932649998398564616446219e-6),  /* zeta(18) -1 */
        SLC_TYPE( 1.9082127165539389256569577951e-6),  /* zeta(19) -1 */
        SLC_TYPE( 9.5396203387279611315203868344e-7),  /* zeta(20) -1 */
        SLC_TYPE( 4.7693298678780646311671960437e-7),  /* zeta(21) -1 */
        SLC_TYPE( 2.3845050272773299000364818675e-7),  /* zeta(22) -1 */
        SLC_TYPE( 1.1921992596531107306778871888e-7),  /* zeta(23) -1 */
        SLC_TYPE( 5.9608189051259479612440207935e-8),  /* zeta(24) -1 */
        SLC_TYPE( 2.9803503514652280186063705069e-8),  /* zeta(25) -1 */
        SLC_TYPE( 1.4901554828365041234658506630e-8),  /* zeta(26) -1 */
        SLC_TYPE( 7.4507117898354294919810041706e-9),  /* zeta(27) -1 */
        SLC_TYPE( 3.7253340247884570548192040184e-9),  /* zeta(28) -1 */
        SLC_TYPE( 1.8626597235130490064039099454e-9),  /* zeta(29) -1 */
        SLC_TYPE( 9.3132743241966818287176473502e-10), /* zeta(30) -1 */
        SLC_TYPE( 4.6566290650337840729892332512e-10), /* zeta(31) -1 */
        SLC_TYPE( 2.3283118336765054920014559759e-10), /* zeta(32) -1 */
        SLC_TYPE( 1.1641550172700519775929738354e-10), /* zeta(33) -1 */
        SLC_TYPE( 5.8207720879027008892436859891e-11), /* zeta(34) -1 */
        SLC_TYPE( 2.9103850444970996869294252278e-11), /* zeta(35) -1 */
        SLC_TYPE( 1.4551921891041984235929632245e-11), /* zeta(36) -1 */
        SLC_TYPE( 7.2759598350574810145208690123e-12), /* zeta(37) -1 */
        SLC_TYPE( 3.6379795473786511902372363558e-12), /* zeta(38) -1 */
        SLC_TYPE( 1.8189896503070659475848321007e-12), /* zeta(39) -1 */
        SLC_TYPE( 9.0949478402638892825331183869e-13), /* zeta(40) -1 */
        SLC_TYPE( 4.5474737830421540267991120294e-13), /* zeta(41) -1 */
        SLC_TYPE( 2.2737368458246525152268215779e-13), /* zeta(42) -1 */
        SLC_TYPE( 1.1368684076802278493491048380e-13), /* zeta(43) -1 */
        SLC_TYPE( 5.6843419876275856092771829675e-14), /* zeta(44) -1 */
        SLC_TYPE( 2.8421709768893018554550737049e-14), /* zeta(45) -1 */
        SLC_TYPE( 1.4210854828031606769834307141e-14), /* zeta(46) -1 */
        SLC_TYPE( 7.1054273952108527128773544799e-15), /* zeta(47) -1 */
        SLC_TYPE( 3.5527136913371136732984695340e-15), /* zeta(48) -1 */
        SLC_TYPE( 1.7763568435791203274733490144e-15), /* zeta(49) -1 */
        SLC_TYPE( 8.8817842109308159030960913863e-16), /* zeta(50) -1 */
        SLC_TYPE( 4.4408921031438133641977709402e-16), /* zeta(51) -1 */
        SLC_TYPE( 2.2204460507980419839993200942e-16), /* zeta(52) -1 */
        SLC_TYPE( 1.1102230251410661337205445699e-16), /* zeta(53) -1 */
        SLC_TYPE( 5.5511151248454812437237365905e-17), /* zeta(54) -1 */
        SLC_TYPE( 2.7755575621361241725816324538e-17), /* zeta(55) -1 */
        SLC_TYPE( 1.3877787809725232762839094906e-17), /* zeta(56) -1 */
        SLC_TYPE( 6.9388939045441536974460853262e-18), /* zeta(57) -1 */
        SLC_TYPE( 3.4694469521659226247442714961e-18), /* zeta(58) -1 */
        SLC_TYPE( 1.7347234760475765720489729699e-18), /* zeta(59) -1 */
        SLC_TYPE( 8.6736173801199337283420550673e-19), /* zeta(60) -1 */
        SLC_TYPE( 4.3368086900206504874970235659e-19), /* zeta(61) -1 */
        SLC_TYPE( 2.1684043449972197850139101683e-19), /* zeta(62) -1 */
        SLC_TYPE( 1.0842021724942414063012711165e-19), /* zeta(63) -1 */
        SLC_TYPE( 5.4210108624566454109187004043e-20), /* zeta(64) -1 */
        SLC_TYPE( 2.7105054312234688319546213119e-20), /* zeta(65) -1 */
        SLC_TYPE( 1.3552527156101164581485233996e-20), /* zeta(66) -1 */
        SLC_TYPE( 6.7762635780451890979952987415e-21), /* zeta(67) -1 */
        SLC_TYPE( 3.3881317890207968180857031004e-21), /* zeta(68) -1 */
        SLC_TYPE( 1.6940658945097991654064927471e-21), /* zeta(69) -1 */
        SLC_TYPE( 8.4703294725469983482469926091e-22), /* zeta(70) -1 */
        SLC_TYPE( 4.2351647362728333478622704833e-22), /* zeta(71) -1 */
        SLC_TYPE( 2.1175823681361947318442094398e-22), /* zeta(72) -1 */
        SLC_TYPE( 1.0587911840680233852265001539e-22), /* zeta(73) -1 */
        SLC_TYPE( 5.2939559203398703238139123029e-23), /* zeta(74) -1 */
        SLC_TYPE( 2.6469779601698529611341166842e-23), /* zeta(75) -1 */
        SLC_TYPE( 1.3234889800848990803094510250e-23), /* zeta(76) -1 */
        SLC_TYPE( 6.6174449004244040673552453323e-24), /* zeta(77) -1 */
        SLC_TYPE( 3.3087224502121715889469563843e-24), /* zeta(78) -1 */
        SLC_TYPE( 1.6543612251060756462299236771e-24), /* zeta(79) -1 */
        SLC_TYPE( 8.2718061255303444036711056167e-25), /* zeta(80) -1 */
        SLC_TYPE( 4.1359030627651609260093824555e-25), /* zeta(81) -1 */
        SLC_TYPE( 2.0679515313825767043959679193e-25), /* zeta(82) -1 */
        SLC_TYPE( 1.0339757656912870993284095591e-25), /* zeta(83) -1 */
        SLC_TYPE( 5.1698788284564313204101332166e-26), /* zeta(84) -1 */
        SLC_TYPE( 2.5849394142282142681277617708e-26), /* zeta(85) -1 */
        SLC_TYPE( 1.2924697071141066700381126118e-26), /* zeta(86) -1 */
        SLC_TYPE( 6.4623485355705318034380021611e-27), /* zeta(87) -1 */
        SLC_TYPE( 3.2311742677852653861348141180e-27), /* zeta(88) -1 */
        SLC_TYPE( 1.6155871338926325212060114057e-27), /* zeta(89) -1 */
        SLC_TYPE( 8.0779356694631620331587381863e-28), /* zeta(90) -1 */
        SLC_TYPE( 4.0389678347315808256222628129e-28), /* zeta(91) -1 */
        SLC_TYPE( 2.0194839173657903491587626465e-28), /* zeta(92) -1 */
        SLC_TYPE( 1.0097419586828951533619250700e-28), /* zeta(93) -1 */
        SLC_TYPE( 5.0487097934144756960847711725e-29), /* zeta(94) -1 */
        SLC_TYPE( 2.5243548967072378244674341938e-29), /* zeta(95) -1 */
        SLC_TYPE( 1.2621774483536189043753999660e-29), /* zeta(96) -1 */
        SLC_TYPE( 6.3108872417680944956826093943e-30), /* zeta(97) -1 */
        SLC_TYPE( 3.1554436208840472391098412184e-30), /* zeta(98) -1 */
        SLC_TYPE( 1.5777218104420236166444327830e-30), /* zeta(99) -1 */
        SLC_TYPE( 7.8886090522101180735205378276e-31)  /* zeta(100)-1 */
    );
    return table[n];
}

/* eta(n) for n=0..ETA_POS_TABLE_NMAX; index = n.
 * All values lie in [0.5, 1.0] so no float overflow; single table for both modes. */
DEVICE_FUNC slc_type slc_sf_eta_pos_int_lookup(slc_int_type n)
{
    const slc_type table[101] = slc_type[101](
        SLC_TYPE(0.50000000000000000000000000000),   /* eta(0)   */
        SLC_TYPE(M_LN2),                             /* eta(1)   */
        SLC_TYPE(0.82246703342411321823620758332),   /* eta(2)   */
        SLC_TYPE(0.90154267736969571404980362113),   /* eta(3)   */
        SLC_TYPE(0.94703282949724591757650323447),   /* eta(4)   */
        SLC_TYPE(0.97211977044690930593565514355),   /* eta(5)   */
        SLC_TYPE(0.98555109129743510409843924448),   /* eta(6)   */
        SLC_TYPE(0.99259381992283028267042571313),   /* eta(7)   */
        SLC_TYPE(0.99623300185264789922728926008),   /* eta(8)   */
        SLC_TYPE(0.99809429754160533076778303185),   /* eta(9)   */
        SLC_TYPE(0.99903950759827156563922184570),   /* eta(10)  */
        SLC_TYPE(0.99951714349806075414409417483),   /* eta(11)  */
        SLC_TYPE(0.99975768514385819085317967871),   /* eta(12)  */
        SLC_TYPE(0.99987854276326511549217499282),   /* eta(13)  */
        SLC_TYPE(0.99993917034597971817095419226),   /* eta(14)  */
        SLC_TYPE(0.99996955121309923808263293263),   /* eta(15)  */
        SLC_TYPE(0.99998476421490610644168277496),   /* eta(16)  */
        SLC_TYPE(0.99999237829204101197693787224),   /* eta(17)  */
        SLC_TYPE(0.99999618786961011347968922641),   /* eta(18)  */
        SLC_TYPE(0.99999809350817167510685649297),   /* eta(19)  */
        SLC_TYPE(0.99999904661158152211505084256),   /* eta(20)  */
        SLC_TYPE(0.99999952325821554281631666433),   /* eta(21)  */
        SLC_TYPE(0.99999976161323082254789720494),   /* eta(22)  */
        SLC_TYPE(0.99999988080131843950322382485),   /* eta(23)  */
        SLC_TYPE(0.99999994039889239462836140314),   /* eta(24)  */
        SLC_TYPE(0.99999997019885696283441513311),   /* eta(25)  */
        SLC_TYPE(0.99999998509923199656878766181),   /* eta(26)  */
        SLC_TYPE(0.99999999254955048496351585274),   /* eta(27)  */
        SLC_TYPE(0.99999999627475340010872752767),   /* eta(28)  */
        SLC_TYPE(0.99999999813736941811218674656),   /* eta(29)  */
        SLC_TYPE(0.99999999906868228145397862728),   /* eta(30)  */
        SLC_TYPE(0.99999999953434033145421751469),   /* eta(31)  */
        SLC_TYPE(0.99999999976716989595149082282),   /* eta(32)  */
        SLC_TYPE(0.99999999988358485804603047265),   /* eta(33)  */
        SLC_TYPE(0.99999999994179239904531592388),   /* eta(34)  */
        SLC_TYPE(0.99999999997089618952980952258),   /* eta(35)  */
        SLC_TYPE(0.99999999998544809143388476396),   /* eta(36)  */
        SLC_TYPE(0.99999999999272404460658475006),   /* eta(37)  */
        SLC_TYPE(0.99999999999636202193316875550),   /* eta(38)  */
        SLC_TYPE(0.99999999999818101084320873555),   /* eta(39)  */
        SLC_TYPE(0.99999999999909050538047887809),   /* eta(40)  */
        SLC_TYPE(0.99999999999954525267653087357),   /* eta(41)  */
        SLC_TYPE(0.99999999999977262633369589773),   /* eta(42)  */
        SLC_TYPE(0.99999999999988631316532476488),   /* eta(43)  */
        SLC_TYPE(0.99999999999994315658215465336),   /* eta(44)  */
        SLC_TYPE(0.99999999999997157829090808339),   /* eta(45)  */
        SLC_TYPE(0.99999999999998578914539762720),   /* eta(46)  */
        SLC_TYPE(0.99999999999999289457268000875),   /* eta(47)  */
        SLC_TYPE(0.99999999999999644728633373609),   /* eta(48)  */
        SLC_TYPE(0.99999999999999822364316477861),   /* eta(49)  */
        SLC_TYPE(0.99999999999999911182158169283),   /* eta(50)  */
        SLC_TYPE(0.99999999999999955591079061426),   /* eta(51)  */
        SLC_TYPE(0.99999999999999977795539522974),   /* eta(52)  */
        SLC_TYPE(0.99999999999999988897769758908),   /* eta(53)  */
        SLC_TYPE(0.99999999999999994448884878594),   /* eta(54)  */
        SLC_TYPE(0.99999999999999997224442439010),   /* eta(55)  */
        SLC_TYPE(0.99999999999999998612221219410),   /* eta(56)  */
        SLC_TYPE(0.99999999999999999306110609673),   /* eta(57)  */
        SLC_TYPE(0.99999999999999999653055304826),   /* eta(58)  */
        SLC_TYPE(0.99999999999999999826527652409),   /* eta(59)  */
        SLC_TYPE(0.99999999999999999913263826204),   /* eta(60)  */
        SLC_TYPE(0.99999999999999999956631913101),   /* eta(61)  */
        SLC_TYPE(0.99999999999999999978315956551),   /* eta(62)  */
        SLC_TYPE(0.99999999999999999989157978275),   /* eta(63)  */
        SLC_TYPE(0.99999999999999999994578989138),   /* eta(64)  */
        SLC_TYPE(0.99999999999999999997289494569),   /* eta(65)  */
        SLC_TYPE(0.99999999999999999998644747284),   /* eta(66)  */
        SLC_TYPE(0.99999999999999999999322373642),   /* eta(67)  */
        SLC_TYPE(0.99999999999999999999661186821),   /* eta(68)  */
        SLC_TYPE(0.99999999999999999999830593411),   /* eta(69)  */
        SLC_TYPE(0.99999999999999999999915296705),   /* eta(70)  */
        SLC_TYPE(0.99999999999999999999957648353),   /* eta(71)  */
        SLC_TYPE(0.99999999999999999999978824176),   /* eta(72)  */
        SLC_TYPE(0.99999999999999999999989412088),   /* eta(73)  */
        SLC_TYPE(0.99999999999999999999994706044),   /* eta(74)  */
        SLC_TYPE(0.99999999999999999999997353022),   /* eta(75)  */
        SLC_TYPE(0.99999999999999999999998676511),   /* eta(76)  */
        SLC_TYPE(0.99999999999999999999999338256),   /* eta(77)  */
        SLC_TYPE(0.99999999999999999999999669128),   /* eta(78)  */
        SLC_TYPE(0.99999999999999999999999834564),   /* eta(79)  */
        SLC_TYPE(0.99999999999999999999999917282),   /* eta(80)  */
        SLC_TYPE(0.99999999999999999999999958641),   /* eta(81)  */
        SLC_TYPE(0.99999999999999999999999979320),   /* eta(82)  */
        SLC_TYPE(0.99999999999999999999999989660),   /* eta(83)  */
        SLC_TYPE(0.99999999999999999999999994830),   /* eta(84)  */
        SLC_TYPE(0.99999999999999999999999997415),   /* eta(85)  */
        SLC_TYPE(0.99999999999999999999999998708),   /* eta(86)  */
        SLC_TYPE(0.99999999999999999999999999354),   /* eta(87)  */
        SLC_TYPE(0.99999999999999999999999999677),   /* eta(88)  */
        SLC_TYPE(0.99999999999999999999999999838),   /* eta(89)  */
        SLC_TYPE(0.99999999999999999999999999919),   /* eta(90)  */
        SLC_TYPE(0.99999999999999999999999999960),   /* eta(91)  */
        SLC_TYPE(0.99999999999999999999999999980),   /* eta(92)  */
        SLC_TYPE(0.99999999999999999999999999990),   /* eta(93)  */
        SLC_TYPE(0.99999999999999999999999999995),   /* eta(94)  */
        SLC_TYPE(0.99999999999999999999999999997),   /* eta(95)  */
        SLC_TYPE(0.99999999999999999999999999999),   /* eta(96)  */
        SLC_TYPE(0.99999999999999999999999999999),   /* eta(97)  */
        SLC_TYPE(1.00000000000000000000000000000),   /* eta(98)  */
        SLC_TYPE(1.00000000000000000000000000000),   /* eta(99)  */
        SLC_TYPE(1.00000000000000000000000000000)    /* eta(100) */
    );
    return table[n];
}

/* eta(n) for odd negative n; index = -(n+1)/2 (n=-1→0, n=-3→1, ...) */
DEVICE_FUNC slc_type slc_sf_eta_neg_int_lookup(slc_int_type n)
{
#ifdef SLC_DOUBLE
    const slc_type table[50] = slc_type[50](
        SLC_TYPE( 0.25000000000000000000000000000),  /* eta(-1)  */
        SLC_TYPE(-0.12500000000000000000000000000),  /* eta(-3)  */
        SLC_TYPE( 0.25000000000000000000000000000),  /* eta(-5)  */
        SLC_TYPE(-1.06250000000000000000000000000),  /* eta(-7)  */
        SLC_TYPE( 7.75000000000000000000000000000),  /* eta(-9)  */
        SLC_TYPE(-86.3750000000000000000000000000),  /* eta(-11) */
        SLC_TYPE( 1365.25000000000000000000000000),  /* eta(-13) */
        SLC_TYPE(-29049.0312500000000000000000000),  /* eta(-15) */
        SLC_TYPE( 800572.750000000000000000000000),  /* eta(-17) */
        SLC_TYPE(-2.7741322625000000000000000000e+7),/* eta(-19) */
        SLC_TYPE( 1.1805291302500000000000000000e+9),/* eta(-21) */
        SLC_TYPE(-6.0523980051687500000000000000e+10),/* eta(-23)*/
        SLC_TYPE( 3.6794167785377500000000000000e+12),/* eta(-25)*/
        SLC_TYPE(-2.6170760990658387500000000000e+14),/* eta(-27)*/
        SLC_TYPE( 2.1531418140800295250000000000e+16),/* eta(-29)*/
        SLC_TYPE(-2.0288775575173015930156250000e+18),/* eta(-31)*/
        SLC_TYPE( 2.1708009902623770590275000000e+20),/* eta(-33)*/
        SLC_TYPE(-2.6173826968455814932120125000e+22),/* eta(-35)*/
        SLC_TYPE( 3.5324148876863877826668602500e+24),/* eta(-37)*/
        SLC_TYPE(-5.3042033406864906641493838981e+26),/* eta(-39)*/
        SLC_TYPE( 8.8138218364311576767253114668e+28),/* eta(-41)*/
        SLC_TYPE(-1.6128065107490778547354654864e+31),/* eta(-43)*/
        SLC_TYPE( 3.2355470001722734208527794569e+33),/* eta(-45)*/
        SLC_TYPE(-7.0876727476537493198506645215e+35),/* eta(-47)*/
        SLC_TYPE( 1.6890450341293965779175629389e+38),/* eta(-49)*/
        SLC_TYPE(-4.3639690731216831157655651358e+40),/* eta(-51)*/
        SLC_TYPE( 1.2185998827061261322605065672e+43),/* eta(-53)*/
        SLC_TYPE(-3.6670584803153006180101262324e+45),/* eta(-55)*/
        SLC_TYPE( 1.1859898526302099104271449748e+48),/* eta(-57)*/
        SLC_TYPE(-4.1120769493584015047981746438e+50),/* eta(-59)*/
        SLC_TYPE( 1.5249042436787620309090168687e+53),/* eta(-61)*/
        SLC_TYPE(-6.0349693196941307074572991901e+55),/* eta(-63)*/
        SLC_TYPE( 2.5437161764210695823197691519e+58),/* eta(-65)*/
        SLC_TYPE(-1.1396923802632287851130360170e+61),/* eta(-67)*/
        SLC_TYPE( 5.4180861064753979196802726455e+63),/* eta(-69)*/
        SLC_TYPE(-2.7283654799994373847287197104e+66),/* eta(-71)*/
        SLC_TYPE( 1.4529750514918543238511171663e+69),/* eta(-73)*/
        SLC_TYPE(-8.1705519371067450079777183386e+71),/* eta(-75)*/
        SLC_TYPE( 4.8445781606678367790247757259e+74),/* eta(-77)*/
        SLC_TYPE(-3.0246694206649519336179448018e+77),/* eta(-79)*/
        SLC_TYPE( 1.9858807961690493054169047970e+80),/* eta(-81)*/
        SLC_TYPE(-1.3694474620720086994386818232e+83),/* eta(-83)*/
        SLC_TYPE( 9.9070382984295807826303785989e+85),/* eta(-85)*/
        SLC_TYPE(-7.5103780796592645925968460677e+88),/* eta(-87)*/
        SLC_TYPE( 5.9598418264260880840077992227e+91),/* eta(-89)*/
        SLC_TYPE(-4.9455988887500020399263196307e+94),/* eta(-91)*/
        SLC_TYPE( 4.2873596927020241277675775935e+97),/* eta(-93)*/
        SLC_TYPE(-3.8791952037716162900707994047e+100),/* eta(-95)*/
        SLC_TYPE( 3.6600317773156342245401829308e+103),/* eta(-97)*/
        SLC_TYPE(-3.5978775704117283875784869570e+106) /* eta(-99)*/
    );
#else
    /* float: eta(-51) ≈ -4.36e40 > FLT_MAX; table covers only n=-1..-49 */
    const slc_type table[25] = slc_type[25](
        SLC_TYPE( 0.25000000000000000000000000000),  /* eta(-1)  */
        SLC_TYPE(-0.12500000000000000000000000000),  /* eta(-3)  */
        SLC_TYPE( 0.25000000000000000000000000000),  /* eta(-5)  */
        SLC_TYPE(-1.06250000000000000000000000000),  /* eta(-7)  */
        SLC_TYPE( 7.75000000000000000000000000000),  /* eta(-9)  */
        SLC_TYPE(-86.3750000000000000000000000000),  /* eta(-11) */
        SLC_TYPE( 1365.25000000000000000000000000),  /* eta(-13) */
        SLC_TYPE(-29049.0312500000000000000000000),  /* eta(-15) */
        SLC_TYPE( 800572.750000000000000000000000),  /* eta(-17) */
        SLC_TYPE(-2.7741322625000000000000000000e+7),/* eta(-19) */
        SLC_TYPE( 1.1805291302500000000000000000e+9),/* eta(-21) */
        SLC_TYPE(-6.0523980051687500000000000000e+10),/* eta(-23)*/
        SLC_TYPE( 3.6794167785377500000000000000e+12),/* eta(-25)*/
        SLC_TYPE(-2.6170760990658387500000000000e+14),/* eta(-27)*/
        SLC_TYPE( 2.1531418140800295250000000000e+16),/* eta(-29)*/
        SLC_TYPE(-2.0288775575173015930156250000e+18),/* eta(-31)*/
        SLC_TYPE( 2.1708009902623770590275000000e+20),/* eta(-33)*/
        SLC_TYPE(-2.6173826968455814932120125000e+22),/* eta(-35)*/
        SLC_TYPE( 3.5324148876863877826668602500e+24),/* eta(-37)*/
        SLC_TYPE(-5.3042033406864906641493838981e+26),/* eta(-39)*/
        SLC_TYPE( 8.8138218364311576767253114668e+28),/* eta(-41)*/
        SLC_TYPE(-1.6128065107490778547354654864e+31),/* eta(-43)*/
        SLC_TYPE( 3.2355470001722734208527794569e+33),/* eta(-45)*/
        SLC_TYPE(-7.0876727476537493198506645215e+35),/* eta(-47)*/
        SLC_TYPE( 1.6890450341293965779175629389e+38) /* eta(-49)*/
    );
#endif
    return table[-(n + 1) / 2];
}

DEVICE_FUNC slc_result slc_sf_zeta_int_r(bool compute_err, slc_int_type n)
{
    if (n < 0) {
        if (!SLC_IS_ODD(n)) {
            return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
        } else if (n > -ZETA_NEG_TABLE_NMAX) {
            slc_type val = slc_sf_zeta_neg_int_lookup(n);
#ifdef SLC_DOUBLE
            slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#else
            slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#endif
            return SLC_RESULT(val, err);
        } else {
            return slc_sf_zeta_r(compute_err, slc_type(n));
        }
    } else if (n == 1) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    } else if (n <= ZETA_POS_TABLE_NMAX) {
        slc_type val = SLC_TYPE(1.0) + slc_sf_zetam1_pos_int_lookup(n);
#ifdef SLC_DOUBLE
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#else
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#endif
        return SLC_RESULT(val, err);
    } else {
#ifdef SLC_DOUBLE
        slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) : SLC_TYPE(0.0);
#else
        slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) : SLC_TYPE(0.0);
#endif
        return SLC_RESULT(SLC_TYPE(1.0), err);
    }
}
DEVICE_FUNC slc_type slc_sf_zeta_int(slc_int_type n) { return slc_sf_zeta_int_r(false, n).x; }

DEVICE_FUNC slc_result slc_sf_zetam1_int_r(bool compute_err, slc_int_type n)
{
    if (n < 0) {
        if (!SLC_IS_ODD(n)) {
            /* zeta is exactly zero at negative even integers, so zetam1 = -1 */
            return SLC_RESULT(SLC_TYPE(-1.0), SLC_TYPE(0.0));
        } else if (n > -ZETA_NEG_TABLE_NMAX) {
            slc_type val = slc_sf_zeta_neg_int_lookup(n) - SLC_TYPE(1.0);
#ifdef SLC_DOUBLE
            slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#else
            slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#endif
            return SLC_RESULT(val, err);
        } else {
            /* subtracting 1 is negligible at this magnitude; reuse zeta directly */
            return slc_sf_zeta_r(compute_err, slc_type(n));
        }
    } else if (n == 1) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    } else if (n <= ZETA_POS_TABLE_NMAX) {
        slc_type val = slc_sf_zetam1_pos_int_lookup(n);
#ifdef SLC_DOUBLE
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#else
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#endif
        return SLC_RESULT(val, err);
    } else {
        return slc_sf_zetam1_r(compute_err, slc_type(n));
    }
}
DEVICE_FUNC slc_type slc_sf_zetam1_int(slc_int_type n) { return slc_sf_zetam1_int_r(false, n).x; }

DEVICE_FUNC slc_result slc_sf_eta_int_r(bool compute_err, slc_int_type n)
{
#ifdef SLC_DOUBLE
    slc_type eps = SLC_TYPE(SLC_EPSILON);
#else
    slc_type eps = SLC_TYPE(SLC_EPSILON);
#endif

    if (n > ETA_POS_TABLE_NMAX) {
        return SLC_RESULT(SLC_TYPE(1.0), compute_err ? eps : SLC_TYPE(0.0));
    } else if (n >= 0) {
        slc_type val = slc_sf_eta_pos_int_lookup(n);
        slc_type err = compute_err ? SLC_TYPE(2.0) * eps * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else {
        if (!SLC_IS_ODD(n)) {
            return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
        } else if (n > -ETA_NEG_TABLE_NMAX) {
            slc_type val = slc_sf_eta_neg_int_lookup(n);
            slc_type err = compute_err ? SLC_TYPE(2.0) * eps * FABS(val) : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        } else {
            /* η(n) = (1 − 2^(1−n))·ζ(n) ≈ −2^(1−n)·ζ(n) for large |n| */
            slc_type ln2_1mn = SLC_TYPE(M_LN2) * (SLC_TYPE(1.0) - slc_type(n));
            slc_type p       = exp(ln2_1mn);
            slc_result z     = slc_sf_zeta_int_r(compute_err, n);
            slc_type val     = -p * z.x;
            slc_type p_err   = FABS(ln2_1mn) * eps * FABS(p);
            slc_type err     = compute_err
                ? FABS(p_err * ln2_1mn * z.x) + z.y * FABS(p) + SLC_TYPE(2.0) * eps * FABS(val)
                : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        }
    }
}
DEVICE_FUNC slc_type slc_sf_eta_int(slc_int_type n) { return slc_sf_eta_int_r(false, n).x; }

/* -------------------------------------------------------------------------
 * slc_sf_hzeta_r -- Hurwitz zeta function ζ(s,q)
 *
 * GSL reference: gsl/specfunc/zeta.c : gsl_sf_hzeta_e
 *
 * Branches (s > 1, q > 0 required):
 *   s <= 1 || q <= 0           : NAN (domain error)
 *   -s*log(q) < LOG_MIN + 1    : 0   (underflow; Divergence: GSL UNDERFLOW_ERROR)
 *   -s*log(q) > LOG_MAX - 1    : NAN (overflow)
 *   s > 54 && (q<1 || q<0.25) : pow(q,−s)              [1-term or 3-term approx]
 *   s > 27 && q < 1            : q^(−s)*(1+(q/(1+q))^s+(q/(2+q))^s)
 *   otherwise                  : Euler-Maclaurin with 10 direct terms +
 *                                12 Bernoulli correction terms (hzeta_c[15])
 *
 * Coefficient table hzeta_c[15] = B_{2j}/(2j)!, j=0..14, defined locally.
 *
 * Dependencies: SLC_LOG_MIN, SLC_LOG_MAX, SLC_EPSILON, SLC_NAN,
 *               FABS, pow, log, SLC_TYPE, SLC_RESULT, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hzeta_r(bool compute_err, slc_type s, slc_type q)
{
    if (s <= SLC_TYPE(1.0) || q <= SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type ln_term0 = -s * log(q);

    /* Divergence: GSL returns UNDERFLOW_ERROR; SLC returns 0 silently */
    if (ln_term0 < SLC_TYPE(SLC_LOG_MIN) + SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));

    if (ln_term0 > SLC_TYPE(SLC_LOG_MAX) - SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type EPS       = SLC_TYPE(SLC_EPSILON);
    slc_type max_bits  = SLC_TYPE(54.0);

    /* Single-term approximation: all terms beyond k=0 are below machine epsilon */
    if ((s > max_bits && q < SLC_TYPE(1.0)) ||
        (s > SLC_TYPE(0.5) * max_bits && q < SLC_TYPE(0.25))) {
        slc_type val = pow(q, -s);
        slc_type err = compute_err ? SLC_TYPE(2.0) * EPS * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* Three-term approximation */
    if (s > SLC_TYPE(0.5) * max_bits && q < SLC_TYPE(1.0)) {
        slc_type p1  = pow(q, -s);
        slc_type p2  = pow(q / (SLC_TYPE(1.0) + q), s);
        slc_type p3  = pow(q / (SLC_TYPE(2.0) + q), s);
        slc_type val = p1 * (SLC_TYPE(1.0) + p2 + p3);
        slc_type err = compute_err
            ? (SLC_TYPE(0.5) * s + SLC_TYPE(2.0)) * EPS * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* Euler-Maclaurin summation [Moshier p.400].
     * hzeta_c[j] = B_{2j}/(2j)!, j = 0..14 */
    const slc_type hzeta_c[15] = slc_type[15](
         1.00000000000000000000000000000e+00,
         8.33333333333333333333333333333e-02,
        -1.38888888888888888888888888889e-03,
         3.30687830687830687830687830687e-05,
        -8.26719576719576719576719576720e-07,
         2.08767569878680989792100903210e-08,
        -5.28419013868749318484768220220e-10,
         1.33825365306846788328269809750e-11,
        -3.38968029632258286683019539120e-13,
         8.58606205627784456413590545040e-15,
        -2.17486869855806187304151641390e-16,
         5.50900282836022951520265260890e-18,
        -1.39544646858125233407076862640e-19,
         3.53470703962946747169322997780e-21,
        -8.95351742703754685040261131810e-23
    );

    const int jmax = 12;
    const int kmax = 10;

    slc_type pmax = pow(SLC_TYPE(kmax) + q, -s);
    slc_type scp  = s;
    slc_type pcp  = pmax / (SLC_TYPE(kmax) + q);
    slc_type ans  = pmax * ((SLC_TYPE(kmax) + q) / (s - SLC_TYPE(1.0)) + SLC_TYPE(0.5));

    for (int k = 0; k < kmax; k++)
        ans += pow(SLC_TYPE(k) + q, -s);

    for (int j = 0; j <= jmax; j++) {
        slc_type delta = hzeta_c[j + 1] * scp * pcp;
        ans += delta;
        if (FABS(delta / ans) < SLC_TYPE(0.5) * EPS) break;
        scp *= (s + SLC_TYPE(2*j + 1)) * (s + SLC_TYPE(2*j + 2));
        pcp /= (SLC_TYPE(kmax) + q) * (SLC_TYPE(kmax) + q);
    }

    slc_type err = compute_err
        ? SLC_TYPE(2.0) * SLC_TYPE(jmax + 1) * EPS * FABS(ans)
        : SLC_TYPE(0.0);
    return SLC_RESULT(ans, err);
}

DEVICE_FUNC slc_type slc_sf_hzeta(slc_type s, slc_type q) { return slc_sf_hzeta_r(false, s, q).x; }

#endif
