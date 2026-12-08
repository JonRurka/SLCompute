#ifndef _SLC_SPECFUNC_ZETA_INC_
#define _SLC_SPECFUNC_ZETA_INC_

/* s in [0,1): 14-term fit, t = 2s-1; yields c(t), caller divides by (s-1) */
slc_result slc_zeta_cheb_xlt1(bool compute_err, slc_type t)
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
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(c[8]) : SLC_TYPE(0.0);
    return slc_result(val, err);
}
/* s in (1,20] or reflected s<0: 30-term fit, x = (2s-21)/19 or (-19-2s)/19 */
slc_result slc_zeta_cheb_xgt1(bool compute_err, slc_type x)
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
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(c[17]) : SLC_TYPE(0.0);
    return slc_result(val, err);
}

/* ln(ζ(s)−1−2^(−s)) for s in (5,15); t = (s−10)/5 */
slc_result slc_zetam1_cheb_inter(bool compute_err, slc_type t)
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
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(c[12]) : SLC_TYPE(0.0);
    return slc_result(val, err);
}


slc_result slc_sf_zeta_r(bool compute_err, slc_type s)
{
    if (s == SLC_TYPE(1.0)) {
        return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (s >= SLC_TYPE(0.0)) {
        if (s < SLC_TYPE(1.0)) {
            slc_result ch  = slc_zeta_cheb_xlt1(compute_err, SLC_TYPE(2.0)*s - SLC_TYPE(1.0));
            slc_type   val = ch.x / (s - SLC_TYPE(1.0));
            slc_type   err = compute_err
                             ? ch.y / FABS(s - SLC_TYPE(1.0)) + SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                             : SLC_TYPE(0.0);
            return slc_result(val, err);
        }
        else if (s <= SLC_TYPE(20.0)) {
            slc_type   x   = (SLC_TYPE(2.0)*s - SLC_TYPE(21.0)) / SLC_TYPE(19.0);
            slc_result ch  = slc_zeta_cheb_xgt1(compute_err, x);
            slc_type   val = ch.x / (s - SLC_TYPE(1.0));
            slc_type   err = compute_err
                             ? ch.y / (s - SLC_TYPE(1.0)) + SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                             : SLC_TYPE(0.0);
            return slc_result(val, err);
        }
        else {
            /* Euler product through first four primes */
            slc_type f2  = SLC_TYPE(1.0) - pow(SLC_TYPE(2.0), -s);
            slc_type f3  = SLC_TYPE(1.0) - pow(SLC_TYPE(3.0), -s);
            slc_type f5  = SLC_TYPE(1.0) - pow(SLC_TYPE(5.0), -s);
            slc_type f7  = SLC_TYPE(1.0) - pow(SLC_TYPE(7.0), -s);
            slc_type val = SLC_TYPE(1.0) / (f2*f3*f5*f7);
            slc_type err = compute_err ? SLC_TYPE(3.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
            return slc_result(val, err);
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
            zoms_err = compute_err ? ch.y / (-s) + SLC_TYPE(SLC_DBL_EPSILON) * FABS(zoms_val) : SLC_TYPE(0.0);
        }
        else {
            slc_type sm1 = SLC_TYPE(1.0) - s;
            slc_type f2  = SLC_TYPE(1.0) - pow(SLC_TYPE(2.0), -sm1);
            slc_type f3  = SLC_TYPE(1.0) - pow(SLC_TYPE(3.0), -sm1);
            slc_type f5  = SLC_TYPE(1.0) - pow(SLC_TYPE(5.0), -sm1);
            slc_type f7  = SLC_TYPE(1.0) - pow(SLC_TYPE(7.0), -sm1);
            zoms_val = SLC_TYPE(1.0) / (f2*f3*f5*f7);
            zoms_err = compute_err ? SLC_TYPE(3.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(zoms_val) : SLC_TYPE(0.0);
        }

        /* sin(πs/2)/π; zero at negative even integers (trivial zeros of ζ) */
        slc_type sin_term = FMOD(s, SLC_TYPE(2.0)) == SLC_TYPE(0.0)
                            ? SLC_TYPE(0.0)
                            : sin(SLC_TYPE(0.5) * SLC_TYPE(M_PI) * FMOD(s, SLC_TYPE(4.0))) / SLC_TYPE(M_PI);

        if (sin_term == SLC_TYPE(0.0)) {
            return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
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
                err += SLC_TYPE(SLC_DBL_EPSILON) * (FABS(s) + SLC_TYPE(2.0)) * FABS(val);
            }
            return slc_result(val, err);
        }
        else {
            return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
        }
    }
}

slc_type slc_sf_zeta(slc_type s) { return slc_sf_zeta_r(false, s).x; }



slc_result slc_sf_zetam1_r(bool compute_err, slc_type s)
{
    if (s <= SLC_TYPE(5.0)) {
        slc_result z   = slc_sf_zeta_r(compute_err, s);
        return slc_result(z.x - SLC_TYPE(1.0), z.y);
    }
    else if (s < SLC_TYPE(15.0)) {
        slc_type   t   = (s - SLC_TYPE(10.0)) / SLC_TYPE(5.0);
        slc_result ch  = slc_zetam1_cheb_inter(compute_err, t);
        slc_type   val = exp(ch.x) + pow(SLC_TYPE(2.0), -s);
        slc_type   err = compute_err ? (ch.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON)) * val : SLC_TYPE(0.0);
        return slc_result(val, err);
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
                        ? (SLC_TYPE(15.0)/s + SLC_TYPE(1.0)) * SLC_TYPE(6.0) * SLC_TYPE(SLC_DBL_EPSILON) * val
                        : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
}

slc_type slc_sf_zetam1(slc_type s) { return slc_sf_zetam1_r(false, s).x; }

slc_result slc_sf_eta_r(bool compute_err, slc_type s)
{
    if (s > SLC_TYPE(100.0)) {
        slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) : SLC_TYPE(0.0);
        return slc_result(SLC_TYPE(1.0), err);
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
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else {
        /* η(s) = (1 − 2^(1−s)) · ζ(s) */
        slc_type   p_val = exp((SLC_TYPE(1.0) - s) * SLC_TYPE(M_LN2));
        slc_type   p_err = SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(p_val);
        slc_result z     = slc_sf_zeta_r(compute_err, s);
        slc_type   val   = (SLC_TYPE(1.0) - p_val) * z.x;
        slc_type   err   = compute_err
                           ? FABS(p_err * SLC_TYPE(M_LN2) * (SLC_TYPE(1.0) - s) * z.x)
                             + z.y * FABS(p_val)
                             + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                           : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
}

slc_type slc_sf_eta(slc_type s) { return slc_sf_eta_r(false, s).x; }

slc_result slc_sf_eta_int_r(bool compute_err, int n) {}
slc_type   slc_sf_eta_int  (int n) {}

#endif
