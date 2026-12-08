#ifndef _SLC_SPECFUNC_GAMMA_INC_
#define _SLC_SPECFUNC_GAMMA_INC_

#ifndef SLC_SF_LNGAMMA_USE_GPU_IMPL
#define SLC_SF_LNGAMMA_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_GAMMA_USE_GPU_IMPL
#define SLC_SF_GAMMA_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_GAMMASTAR_USE_GPU_IMPL
#define SLC_SF_GAMMASTAR_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_GAMMAINV_USE_GPU_IMPL
#define SLC_SF_GAMMAINV_USE_GPU_IMPL false
#endif

/* Lanczos method for real x > 0; gamma=7, kmax=8 */
slc_result slc_lngamma_lanczos(bool compute_err, slc_type x)
{
    const slc_type LogRootTwoPi = SLC_TYPE(0.9189385332046727418);
    const slc_type c[9] = slc_type[9](
        SLC_TYPE( 0.99999999999980993227684700473478),
        SLC_TYPE( 676.520368121885098567009190444019),
        SLC_TYPE(-1259.13921672240287047156078755283),
        SLC_TYPE( 771.3234287776530788486528258894),
        SLC_TYPE(-176.61502916214059906584551354),
        SLC_TYPE(  12.507343278686904814458936853),
        SLC_TYPE(  -0.13857109526572011689554707),
        SLC_TYPE(   9.984369578019570859563e-6),
        SLC_TYPE(   1.50563273514931155834e-7)
    );

    x -= SLC_TYPE(1.0);

    slc_type Ag = c[0];
    for (int k = 1; k <= 8; k++) { Ag += c[k] / (x + SLC_TYPE(k)); }

    slc_type term1 = (x + SLC_TYPE(0.5)) * log((x + SLC_TYPE(7.5)) / SLC_TYPE(M_E));
    slc_type term2 = LogRootTwoPi + log(Ag);
    slc_type val   = term1 + (term2 - SLC_TYPE(7.0));
    slc_type err   = SLC_TYPE(0.0);
    if (compute_err) {
        err  = SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * (FABS(term1) + FABS(term2) + SLC_TYPE(7.0));
        err += SLC_TYPE(SLC_DBL_EPSILON) * FABS(val);
    }
    return slc_result(val, err);
}

/* (2,2) Pade for log(Gamma(1+eps))/eps, accurate for |eps| < 0.01 */
slc_result slc_lngamma_1_pade(bool compute_err, slc_type eps)
{
    const slc_type n1   = SLC_TYPE(-1.0017419282349508699871138440);
    const slc_type n2   = SLC_TYPE( 1.7364839209922879823280541733);
    const slc_type d1   = SLC_TYPE( 1.2433006018858751556055436011);
    const slc_type d2   = SLC_TYPE( 5.0456274100274010152489597514);
    const slc_type num  = (eps + n1) * (eps + n2);
    const slc_type den  = (eps + d1) * (eps + d2);
    const slc_type pade = SLC_TYPE(2.0816265188662692474880210318) * num / den;

    const slc_type c0 = SLC_TYPE( 0.004785324257581753);
    const slc_type c1 = SLC_TYPE(-0.01192457083645441);
    const slc_type c2 = SLC_TYPE( 0.01931961413960498);
    const slc_type c3 = SLC_TYPE(-0.02594027398725020);
    const slc_type c4 = SLC_TYPE( 0.03141928755021455);
    const slc_type eps5 = eps*eps*eps*eps*eps;
    const slc_type corr = eps5 * (c0 + eps*(c1 + eps*(c2 + eps*(c3 + c4*eps))));

    slc_type val = eps * (pade + corr);
    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return slc_result(val, err);
}

/* (2,2) Pade for log(Gamma(2+eps))/eps, accurate for |eps| < 0.01 */
slc_result slc_lngamma_2_pade(bool compute_err, slc_type eps)
{
    const slc_type n1   = SLC_TYPE( 1.000895834786669227164446568);
    const slc_type n2   = SLC_TYPE( 4.209376735287755081642901277);
    const slc_type d1   = SLC_TYPE( 2.618851904903217274682578255);
    const slc_type d2   = SLC_TYPE(10.85766559900983515322922936);
    const slc_type num  = (eps + n1) * (eps + n2);
    const slc_type den  = (eps + d1) * (eps + d2);
    const slc_type pade = SLC_TYPE(2.85337998765781918463568869) * num / den;

    const slc_type c0 = SLC_TYPE( 0.0001139406357036744);
    const slc_type c1 = SLC_TYPE(-0.0001365435269792533);
    const slc_type c2 = SLC_TYPE( 0.0001067287169183665);
    const slc_type c3 = SLC_TYPE(-0.0000693271800931282);
    const slc_type c4 = SLC_TYPE( 0.0000407220927867950);
    const slc_type eps5 = eps*eps*eps*eps*eps;
    const slc_type corr = eps5 * (c0 + eps*(c1 + eps*(c2 + eps*(c3 + c4*eps))));

    slc_type val = eps * (pade + corr);
    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return slc_result(val, err);
}

/* Series for log|Gamma(eps)|, accurate for |eps| < 0.02 */
slc_result slc_lngamma_sgn_0(bool compute_err, slc_type eps)
{
    const slc_type c1  = SLC_TYPE(-0.07721566490153286061);
    const slc_type c2  = SLC_TYPE(-0.01094400467202744461);
    const slc_type c3  = SLC_TYPE( 0.09252092391911371098);
    const slc_type c4  = SLC_TYPE(-0.01827191316559981266);
    const slc_type c5  = SLC_TYPE( 0.01800493109685479790);
    const slc_type c6  = SLC_TYPE(-0.00685088537872380685);
    const slc_type c7  = SLC_TYPE( 0.00399823955756846603);
    const slc_type c8  = SLC_TYPE(-0.00189430621687107802);
    const slc_type c9  = SLC_TYPE( 0.00097473237804513221);
    const slc_type c10 = SLC_TYPE(-0.00048434392722255893);

    const slc_type g6  = c6 + eps*(c7 + eps*(c8 + eps*(c9 + eps*c10)));
    const slc_type g   = eps*(c1 + eps*(c2 + eps*(c3 + eps*(c4 + eps*(c5 + eps*g6)))));
    const slc_type gee = g + SLC_TYPE(1.0)/(SLC_TYPE(1.0) + eps) + SLC_TYPE(0.5)*eps;

    slc_type val = log(gee / FABS(eps));
    slc_type err = compute_err ? SLC_TYPE(4.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return slc_result(val, err);
}

/* log|Gamma(-N+eps)| near negative integer -N, double-precision for |eps| < 0.02 */
slc_result slc_lngamma_sgn_sing(bool compute_err, int N, slc_type eps)
{
    if (eps == SLC_TYPE(0.0)) {
        return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (N == 1) {
        const slc_type c0 = SLC_TYPE( 0.07721566490153286061);
        const slc_type c1 = SLC_TYPE( 0.08815966957356030521);
        const slc_type c2 = SLC_TYPE(-0.00436125434555340577);
        const slc_type c3 = SLC_TYPE( 0.01391065882004640689);
        const slc_type c4 = SLC_TYPE(-0.00409427227680839100);
        const slc_type c5 = SLC_TYPE( 0.00275661310191541584);
        const slc_type c6 = SLC_TYPE(-0.00124162645565305019);
        const slc_type c7 = SLC_TYPE( 0.00065267976121802783);
        const slc_type c8 = SLC_TYPE(-0.00032205261682710437);
        const slc_type c9 = SLC_TYPE( 0.00016229131039545456);

        const slc_type g5    = c5 + eps*(c6 + eps*(c7 + eps*(c8 + eps*c9)));
        const slc_type g     = eps*(c0 + eps*(c1 + eps*(c2 + eps*(c3 + eps*(c4 + eps*g5)))));
        const slc_type gam_e = g - SLC_TYPE(1.0)
                               - SLC_TYPE(0.5)*eps*(SLC_TYPE(1.0) + SLC_TYPE(3.0)*eps)
                                 / (SLC_TYPE(1.0) - eps*eps);

        slc_type val = log(FABS(gam_e) / FABS(eps));
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else {
        /* series for sin(Pi*(N+1-eps)) / (Pi*eps), modulo sign */
        const slc_type cs1 = SLC_TYPE(-1.6449340668482264365);
        const slc_type cs2 = SLC_TYPE( 0.8117424252833536436);
        const slc_type cs3 = SLC_TYPE(-0.1907518241220842137);
        const slc_type cs4 = SLC_TYPE( 0.0261478478176548005);
        const slc_type cs5 = SLC_TYPE(-0.0023460810354558236);
        const slc_type e2  = eps*eps;
        const slc_type sin_ser = SLC_TYPE(1.0) + e2*(cs1 + e2*(cs2 + e2*(cs3 + e2*(cs4 + e2*cs5))));

        /* Taylor series for ln(Gamma(1+N-eps)) around eps=0 */
        slc_type aeps      = FABS(eps);
        slc_type c0_val    = slc_sf_lnfact_r(compute_err, N).x;
        slc_type c1_val    = slc_sf_psi_int_r(compute_err, N+1).x;
        slc_type c2_val    = slc_sf_psi_1_int_r(compute_err, N+1).x / SLC_TYPE(2.0);
        slc_type psi2      = SLC_TYPE(0.0);
        slc_type psi3      = SLC_TYPE(0.0);
        slc_type psi4      = SLC_TYPE(0.0);
        slc_type psi5      = SLC_TYPE(0.0);
        slc_type psi6      = SLC_TYPE(0.0);
        if (aeps > SLC_TYPE(0.00001)) psi2 = slc_sf_psi_n_r(compute_err, 2, SLC_TYPE(N+1)).x;
        if (aeps > SLC_TYPE(0.0002))  psi3 = slc_sf_psi_n_r(compute_err, 3, SLC_TYPE(N+1)).x;
        if (aeps > SLC_TYPE(0.001))   psi4 = slc_sf_psi_n_r(compute_err, 4, SLC_TYPE(N+1)).x;
        if (aeps > SLC_TYPE(0.005))   psi5 = slc_sf_psi_n_r(compute_err, 5, SLC_TYPE(N+1)).x;
        if (aeps > SLC_TYPE(0.01))    psi6 = slc_sf_psi_n_r(compute_err, 6, SLC_TYPE(N+1)).x;
        slc_type c3_val = psi2 / SLC_TYPE(6.0);
        slc_type c4_val = psi3 / SLC_TYPE(24.0);
        slc_type c5_val = psi4 / SLC_TYPE(120.0);
        slc_type c6_val = psi5 / SLC_TYPE(720.0);
        slc_type c7_val = psi6 / SLC_TYPE(5040.0);
        slc_type lng_ser = c0_val - eps*(c1_val - eps*(c2_val - eps*(c3_val
                           - eps*(c4_val - eps*(c5_val - eps*(c6_val - eps*c7_val))))));

        /* ln|eps*Gamma(-N+eps)| = -ln(Gamma(1+N-eps)) + ln(|eps*Pi/sin(Pi*(N+1-eps))|) */
        slc_type val = -lng_ser - log(sin_ser) + log(SLC_TYPE(M_PI) * FABS(eps));
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
}

/* Stirling correction series Gamma*(x) for x > 10; exp(series/x) → 1 as x → ∞ */
slc_result slc_gammastar_ser(bool compute_err, slc_type x)
{
    const slc_type c0 =  SLC_TYPE(1.0)    / SLC_TYPE(12.0);
    const slc_type c1 = -SLC_TYPE(1.0)    / SLC_TYPE(360.0);
    const slc_type c2 =  SLC_TYPE(1.0)    / SLC_TYPE(1260.0);
    const slc_type c3 = -SLC_TYPE(1.0)    / SLC_TYPE(1680.0);
    const slc_type c4 =  SLC_TYPE(1.0)    / SLC_TYPE(1188.0);
    const slc_type c5 = -SLC_TYPE(691.0)  / SLC_TYPE(360360.0);
    const slc_type c6 =  SLC_TYPE(1.0)    / SLC_TYPE(156.0);
    const slc_type c7 = -SLC_TYPE(3617.0) / SLC_TYPE(122400.0);

    const slc_type y   = SLC_TYPE(1.0) / (x * x);
    const slc_type ser = c0 + y*(c1 + y*(c2 + y*(c3 + y*(c4 + y*(c5 + y*(c6 + y*c7))))));
    slc_type val = exp(ser / x);
    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val * max(SLC_TYPE(1.0), ser / x) : SLC_TYPE(0.0);
    return slc_result(val, err);
}

/* Chebyshev evaluation of log(Gamma(x)/Gamma(8)) for x in [5,10], t = (2x-15)/5 in [-1,1] */
slc_result slc_cheb_gamma_5_10(bool compute_err, slc_type t)
{
    const slc_type c[24] = slc_type[24](
        SLC_TYPE(-1.5285594096661578881275075214),
        SLC_TYPE( 4.8259152300595906319768555035),
        SLC_TYPE( 0.2277712320977614992970601978),
        SLC_TYPE(-0.0138867665685617873604917300),
        SLC_TYPE( 0.0012704876495201082588139723),
        SLC_TYPE(-0.0001393841240254993658962470),
        SLC_TYPE( 0.0000169709242992322702260663),
        SLC_TYPE(-2.2108528820210580075775889168e-06),
        SLC_TYPE( 3.0196602854202309805163918716e-07),
        SLC_TYPE(-4.2705675000079118380587357358e-08),
        SLC_TYPE( 6.2026423818051402794663551945e-09),
        SLC_TYPE(-9.1993973208880910416311405656e-10),
        SLC_TYPE( 1.3875551258028145778301211638e-10),
        SLC_TYPE(-2.1218861491906788718519522978e-11),
        SLC_TYPE( 3.2821736040381439555133562600e-12),
        SLC_TYPE(-5.1260001009953791220611135264e-13),
        SLC_TYPE( 8.0713532554874636696982146610e-14),
        SLC_TYPE(-1.2798522376569209083811628061e-14),
        SLC_TYPE( 2.0417711600852502310258808643e-15),
        SLC_TYPE(-3.2745239502992355776882614137e-16),
        SLC_TYPE( 5.2759418422036579482120897453e-17),
        SLC_TYPE(-8.5354147151695233960425725513e-18),
        SLC_TYPE( 1.3858639703888078291599886143e-18),
        SLC_TYPE(-2.2574398807738626571560124396e-19)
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

/* Gamma(x) for x >= 0.5 */
slc_result slc_gamma_xgthalf(bool compute_err, slc_type x)
{
    if (x == SLC_TYPE(0.5)) {
        slc_type val = SLC_TYPE(M_SQRTPI);
        slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * val : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else if (FABS(x - SLC_TYPE(1.0)) < SLC_TYPE(0.01)) {
        const slc_type eps = x - SLC_TYPE(1.0);
        const slc_type c1 = SLC_TYPE( 0.4227843350984671394);
        const slc_type c2 = SLC_TYPE(-0.01094400467202744461);
        const slc_type c3 = SLC_TYPE( 0.09252092391911371098);
        const slc_type c4 = SLC_TYPE(-0.018271913165599812664);
        const slc_type c5 = SLC_TYPE( 0.018004931096854797895);
        const slc_type c6 = SLC_TYPE(-0.006850885378723806846);
        const slc_type c7 = SLC_TYPE( 0.003998239557568466030);
        slc_type val = SLC_TYPE(1.0)/x + eps*(c1+eps*(c2+eps*(c3+eps*(c4+eps*(c5+eps*(c6+eps*c7))))));
        slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else if (FABS(x - SLC_TYPE(2.0)) < SLC_TYPE(0.01)) {
        const slc_type eps = x - SLC_TYPE(2.0);
        const slc_type c1 = SLC_TYPE( 0.4227843350984671394);
        const slc_type c2 = SLC_TYPE( 0.4118403304264396948);
        const slc_type c3 = SLC_TYPE( 0.08157691924708626638);
        const slc_type c4 = SLC_TYPE( 0.07424901075351389832);
        const slc_type c5 = SLC_TYPE(-0.00026698206874501476832);
        const slc_type c6 = SLC_TYPE( 0.011154045718130991049);
        const slc_type c7 = SLC_TYPE(-0.002852645821155340816);
        const slc_type c8 = SLC_TYPE( 0.0021039333406973880085);
        slc_type val = SLC_TYPE(1.0) + eps*(c1+eps*(c2+eps*(c3+eps*(c4+eps*(c5+eps*(c6+eps*(c7+eps*c8)))))));
        slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else if (x < SLC_TYPE(5.0)) {
        slc_result lg  = slc_lngamma_lanczos(compute_err, x);
        slc_type   val = exp(lg.x);
        slc_type   err = compute_err ? val * (lg.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON)) : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else if (x < SLC_TYPE(10.0)) {
        const slc_type gamma_8 = SLC_TYPE(5040.0);
        slc_type       t       = (SLC_TYPE(2.0)*x - SLC_TYPE(15.0)) / SLC_TYPE(5.0);
        slc_result     c       = slc_cheb_gamma_5_10(compute_err, t);
        slc_type       val     = exp(c.x) * gamma_8;
        slc_type       err     = compute_err ? val * c.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else if (x < SLC_TYPE(171.0)) {
        slc_type   p     = pow(x, SLC_TYPE(0.5)*x);
        slc_type   e     = exp(-x);
        slc_type   q     = (p * e) * p;
        slc_type   pre   = SLC_TYPE(M_SQRT2) * SLC_TYPE(M_SQRTPI) * q / sqrt(x);
        slc_result gstar = slc_gammastar_ser(compute_err, x);
        slc_type   val   = pre * gstar.x;
        slc_type   err   = compute_err ? (x + SLC_TYPE(2.5)) * SLC_TYPE(SLC_DBL_EPSILON) * val : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else {
        return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
}

slc_result slc_sf_lngamma_gsl(bool compute_err, slc_type x)
{
    if (FABS(x - SLC_TYPE(1.0)) < SLC_TYPE(0.01)) {
        slc_result r = slc_lngamma_1_pade(compute_err, x - SLC_TYPE(1.0));
        if (compute_err)
            r.y /= SLC_TYPE(SLC_DBL_EPSILON) + FABS(x - SLC_TYPE(1.0));
        return r;
    }
    else if (FABS(x - SLC_TYPE(2.0)) < SLC_TYPE(0.01)) {
        slc_result r = slc_lngamma_2_pade(compute_err, x - SLC_TYPE(2.0));
        if (compute_err)
            r.y /= SLC_TYPE(SLC_DBL_EPSILON) + FABS(x - SLC_TYPE(2.0));
        return r;
    }
    else if (x >= SLC_TYPE(0.5)) {
        return slc_lngamma_lanczos(compute_err, x);
    }
    else if (x == SLC_TYPE(0.0)) {
        return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (FABS(x) < SLC_TYPE(0.02)) {
        return slc_lngamma_sgn_0(compute_err, x);
    }
    else if (x > -SLC_TYPE(0.5) / (SLC_TYPE(SLC_DBL_EPSILON) * SLC_TYPE(M_PI))) {
        slc_type z  = SLC_TYPE(1.0) - x;
        slc_type s  = sin(SLC_TYPE(M_PI) * z);
        slc_type as = FABS(s);
        if (s == SLC_TYPE(0.0)) {
            return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
        }
        else if (as < SLC_TYPE(M_PI) * SLC_TYPE(0.015)) {
            if (x < SLC_TYPE(-2147483646.0)) {
                return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
            }
            else {
                int      N   = -int(x - SLC_TYPE(0.5));
                slc_type eps = x + SLC_TYPE(N);
                return slc_lngamma_sgn_sing(compute_err, N, eps);
            }
        }
        else {
            slc_result lg_z = slc_lngamma_lanczos(compute_err, z);
            slc_type   val  = SLC_TYPE(M_LNPI) - (log(as) + lg_z.x);
            slc_type   err  = compute_err
                              ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) + lg_z.y
                              : SLC_TYPE(0.0);
            return slc_result(val, err);
        }
    }
    else {
        return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
}

slc_type slc_sf_lngamma_gpu(slc_type x)
{
#if USL_OPENCL
    return lgamma(x);
#else
    return slc_sf_lngamma_gsl(false, x).x;
#endif
}

slc_result slc_sf_lngamma_r(bool compute_err, bool gpu, slc_type x)
{
    if (SLC_SF_LNGAMMA_USE_GPU_IMPL || gpu)
        return slc_result(slc_sf_lngamma_gpu(x), SLC_TYPE(0.0));
    return slc_sf_lngamma_gsl(compute_err, x);
}

slc_type slc_sf_lngamma(bool gpu, slc_type x)
{
    return slc_sf_lngamma_r(false, gpu, x).x;
}

slc_result slc_sf_gamma_gsl(bool compute_err, slc_type x)
{
    if (x >= SLC_TYPE(0.5)) {
        return slc_gamma_xgthalf(compute_err, x);
    }

    int      rint_x = int(floor(x + SLC_TYPE(0.5)));
    slc_type f_x    = x - SLC_TYPE(rint_x);
    slc_type sgn    = SLC_IS_ODD(rint_x) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);

    if (FABS(f_x) < SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON)) {
        return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (x > SLC_TYPE(-169.0)) {
        slc_result lg  = slc_sf_lngamma_gsl(compute_err, x);
        slc_type   ag  = exp(lg.x);
        slc_type   val = sgn * ag;
        slc_type   err = compute_err
                         ? ag * lg.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val)
                         : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else {
        return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
}

slc_type slc_sf_gamma_gpu(slc_type x)
{
#if USL_OPENCL
    return tgamma(x);
#else
    return slc_sf_gamma_gsl(false, x).x;
#endif
}

slc_result slc_sf_gamma_r(bool compute_err, bool gpu, slc_type x)
{
    if (SLC_SF_GAMMA_USE_GPU_IMPL || gpu)
        return slc_result(slc_sf_gamma_gpu(x), SLC_TYPE(0.0));
    return slc_sf_gamma_gsl(compute_err, x);
}

slc_type slc_sf_gamma(bool gpu, slc_type x) { return slc_sf_gamma_r(false, gpu, x).x; }

/* Chebyshev eval of Gamma*(x) directly on [0.5, 2); t = 4/3*(x-0.5) - 1 */
slc_result slc_gammastar_cheb_a(bool compute_err, slc_type t)
{
    const slc_type c[30] = slc_type[30](
        SLC_TYPE( 2.16786447866463034423060819465),
        SLC_TYPE(-0.05533249018745584258035832802),
        SLC_TYPE( 0.01800392431460719960888319748),
        SLC_TYPE(-0.00580919269468937714480019814),
        SLC_TYPE( 0.00186523689488400339978881560),
        SLC_TYPE(-0.00059746524113955531852595159),
        SLC_TYPE( 0.00019125169907783353925426722),
        SLC_TYPE(-0.00006124996546944685735909697),
        SLC_TYPE( 0.00001963889633130842586440945),
        SLC_TYPE(-6.3067741254637180272515795142e-06),
        SLC_TYPE( 2.0288698405861392526872789863e-06),
        SLC_TYPE(-6.5384896660838465981983750582e-07),
        SLC_TYPE( 2.1108698058908865476480734911e-07),
        SLC_TYPE(-6.8260714912274941677892994580e-08),
        SLC_TYPE( 2.2108560875880560555583978510e-08),
        SLC_TYPE(-7.1710331930255456643627187187e-09),
        SLC_TYPE( 2.3290892983985406754602564745e-09),
        SLC_TYPE(-7.5740371598505586754890405359e-10),
        SLC_TYPE( 2.4658267222594334398525312084e-10),
        SLC_TYPE(-8.0362243171659883803428749516e-11),
        SLC_TYPE( 2.6215616826341594653521346229e-11),
        SLC_TYPE(-8.5596155025948750540420068109e-12),
        SLC_TYPE( 2.7970831499487963614315315444e-12),
        SLC_TYPE(-9.1471771211886202805502562414e-13),
        SLC_TYPE( 2.9934720198063397094916415927e-13),
        SLC_TYPE(-9.8026575909753445931073620469e-14),
        SLC_TYPE( 3.2116773667767153777571410671e-14),
        SLC_TYPE(-1.0518035333878147029650507254e-14),
        SLC_TYPE( 3.4144405720185253938994854173e-15),
        SLC_TYPE(-1.0115153943081187052322643819e-15)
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

/* Chebyshev eval of x²(Gamma*(x) - 1 - 1/(12x)) on [2, 10); t = 0.25*(x-2) - 1 */
slc_result slc_gammastar_cheb_b(bool compute_err, slc_type t)
{
    const slc_type c[30] = slc_type[30](
        SLC_TYPE( 0.0057502277273114339831606096782),
        SLC_TYPE( 0.0004496689534965685038254147807),
        SLC_TYPE(-0.0001672763153188717308905047405),
        SLC_TYPE( 0.0000615137014913154794776670946),
        SLC_TYPE(-0.0000223726551711525016380862195),
        SLC_TYPE( 8.0507405356647954540694800545e-06),
        SLC_TYPE(-2.8671077107583395569766746448e-06),
        SLC_TYPE( 1.0106727053742747568362254106e-06),
        SLC_TYPE(-3.5265558477595061262310873482e-07),
        SLC_TYPE( 1.2179216046419401193247254591e-07),
        SLC_TYPE(-4.1619640180795366971160162267e-08),
        SLC_TYPE( 1.4066283500795206892487241294e-08),
        SLC_TYPE(-4.6982570380537099016106141654e-09),
        SLC_TYPE( 1.5491248664620612686423108936e-09),
        SLC_TYPE(-5.0340936319394885789686867772e-10),
        SLC_TYPE( 1.6084448673736032249959475006e-10),
        SLC_TYPE(-5.0349733196835456497619787559e-11),
        SLC_TYPE( 1.5357154939762136997591808461e-11),
        SLC_TYPE(-4.5233809655775649997667176224e-12),
        SLC_TYPE( 1.2664429179254447281068538964e-12),
        SLC_TYPE(-3.2648287937449326771785041692e-13),
        SLC_TYPE( 7.1528272726086133795579071407e-14),
        SLC_TYPE(-9.4831735252566034505739531258e-15),
        SLC_TYPE(-2.3124001991413207293120906691e-15),
        SLC_TYPE( 2.8406613277170391482590129474e-15),
        SLC_TYPE(-1.7245370321618816421281770927e-15),
        SLC_TYPE( 8.6507923128671112154695006592e-16),
        SLC_TYPE(-3.9506563665427555895391869919e-16),
        SLC_TYPE( 1.6779342132074761078792361165e-16),
        SLC_TYPE(-6.0483153034414765129837716260e-17)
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
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(c[19]) : SLC_TYPE(0.0);
    return slc_result(val, err);
}

slc_result slc_sf_gammastar_gsl(bool compute_err, slc_type x)
{
    if (x <= SLC_TYPE(0.0)) {
        return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (x < SLC_TYPE(0.5)) {
        slc_result lg    = slc_sf_lngamma_gsl(compute_err, x);
        slc_type   lx    = log(x);
        slc_type   c     = SLC_TYPE(0.5) * (SLC_TYPE(M_LN2) + SLC_TYPE(M_LNPI));
        slc_type   lnr   = lg.x - (x - SLC_TYPE(0.5)) * lx + x - c;
        slc_type   lnerr = compute_err
                           ? lg.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * ((x + SLC_TYPE(0.5)) * FABS(lx) + c)
                           : SLC_TYPE(0.0);
        slc_type   val   = exp(lnr);
        slc_type   err   = compute_err ? val * lnerr + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * val : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else if (x < SLC_TYPE(2.0)) {
        slc_type   t   = SLC_TYPE(4.0/3.0) * (x - SLC_TYPE(0.5)) - SLC_TYPE(1.0);
        slc_result ch  = slc_gammastar_cheb_a(compute_err, t);
        slc_type   err = compute_err ? ch.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(ch.x) : SLC_TYPE(0.0);
        return slc_result(ch.x, err);
    }
    else if (x < SLC_TYPE(10.0)) {
        slc_type   t   = SLC_TYPE(0.25) * (x - SLC_TYPE(2.0)) - SLC_TYPE(1.0);
        slc_result ch  = slc_gammastar_cheb_b(compute_err, t);
        slc_type   val = ch.x / (x * x) + SLC_TYPE(1.0) + SLC_TYPE(1.0) / (SLC_TYPE(12.0) * x);
        slc_type   err = compute_err ? ch.y / (x * x) + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else {
        return slc_gammastar_ser(compute_err, x);
    }
}

slc_type slc_sf_gammastar_gpu(slc_type x)
{
#if USL_OPENCL
    /* ln(Gamma*(x)) = lgamma(x) - (x-0.5)*ln(x) + x - 0.5*(ln2+lnpi) */
    slc_type lnr = lgamma(x) - (x - SLC_TYPE(0.5)) * log(x) + x
                   - SLC_TYPE(0.5) * (SLC_TYPE(M_LN2) + SLC_TYPE(M_LNPI));
    return exp(lnr);
#else
    return slc_sf_gammastar_gsl(false, x).x;
#endif
}

slc_result slc_sf_gammastar_r(bool compute_err, bool gpu, slc_type x)
{
    if (SLC_SF_GAMMASTAR_USE_GPU_IMPL || gpu)
        return slc_result(slc_sf_gammastar_gpu(x), SLC_TYPE(0.0));
    return slc_sf_gammastar_gsl(compute_err, x);
}

slc_type slc_sf_gammastar(bool gpu, slc_type x) { return slc_sf_gammastar_r(false, gpu, x).x; }

slc_result slc_sf_gammainv_gsl(bool compute_err, slc_type x)
{
    if (x <= SLC_TYPE(0.0) && x == floor(x)) {
        return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (x < SLC_TYPE(0.5)) {
        slc_type sgn = (x > SLC_TYPE(0.0))
                       ? SLC_TYPE(1.0)
                       : (SLC_IS_ODD(int(floor(-x))) ? SLC_TYPE(1.0) : SLC_TYPE(-1.0));
        slc_result lg  = slc_sf_lngamma_gsl(compute_err, x);
        slc_type   val = sgn * exp(-lg.x);
        slc_type   err = compute_err
                         ? FABS(val) * (lg.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON))
                         : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
    else {
        slc_result g = slc_gamma_xgthalf(compute_err, x);
        if (g.x == SLC_TYPE(0.0)) {
            return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0));
        }
        slc_type val = SLC_TYPE(1.0) / g.x;
        slc_type err = compute_err
                       ? (FABS(g.y / g.x) + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON)) * FABS(val)
                       : SLC_TYPE(0.0);
        return slc_result(val, err);
    }
}

slc_type slc_sf_gammainv_gpu(slc_type x)
{
#if USL_OPENCL
    if (x <= SLC_TYPE(0.0) && x == floor(x)) return SLC_TYPE(0.0);
    return SLC_TYPE(1.0) / tgamma(x);
#else
    return slc_sf_gammainv_gsl(false, x).x;
#endif
}

slc_result slc_sf_gammainv_r(bool compute_err, bool gpu, slc_type x)
{
    if (SLC_SF_GAMMAINV_USE_GPU_IMPL || gpu)
        return slc_result(slc_sf_gammainv_gpu(x), SLC_TYPE(0.0));
    return slc_sf_gammainv_gsl(compute_err, x);
}

slc_type slc_sf_gammainv(bool gpu, slc_type x) { return slc_sf_gammainv_r(false, gpu, x).x; }




slc_result slc_sf_lnfact_r (bool compute_err, int n) { return slc_result(SLC_TYPE(0.0), SLC_TYPE(0.0)); }
slc_type   slc_sf_lnfact   (int n) { return slc_sf_lnfact_r(false, n).x; }




#endif
