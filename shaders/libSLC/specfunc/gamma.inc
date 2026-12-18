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

#ifndef SLC_SF_LNBETA_USE_GPU_IMPL
#define SLC_SF_LNBETA_USE_GPU_IMPL true
#endif

/* Lanczos method for real x > 0; gamma=7, kmax=8 */
DEVICE_FUNC slc_result slc_lngamma_lanczos(bool compute_err, slc_type x)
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
        err  = SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * (FABS(term1) + FABS(term2) + SLC_TYPE(7.0));
        err += SLC_TYPE(SLC_EPSILON) * FABS(val);
    }
    return SLC_RESULT(val, err);
}

/* (2,2) Pade for log(Gamma(1+eps))/eps, accurate for |eps| < 0.01 */
DEVICE_FUNC slc_result slc_lngamma_1_pade(bool compute_err, slc_type eps)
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
    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* (2,2) Pade for log(Gamma(2+eps))/eps, accurate for |eps| < 0.01 */
DEVICE_FUNC slc_result slc_lngamma_2_pade(bool compute_err, slc_type eps)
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
    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* Series for log|Gamma(eps)|, accurate for |eps| < 0.02 */
DEVICE_FUNC slc_result slc_lngamma_sgn_0(bool compute_err, slc_type eps)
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
    slc_type err = compute_err ? SLC_TYPE(4.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* log|Gamma(-N+eps)| near negative integer -N, double-precision for |eps| < 0.02 */
DEVICE_FUNC slc_result slc_lngamma_sgn_sing(bool compute_err, int N, slc_type eps)
{
    if (eps == SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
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
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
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
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

/* Stirling correction series Gamma*(x) for x > 10; exp(series/x) → 1 as x → ∞ */
DEVICE_FUNC slc_result slc_gammastar_ser(bool compute_err, slc_type x)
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
    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * val * max(SLC_TYPE(1.0), ser / x) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* Chebyshev evaluation of log(Gamma(x)/Gamma(8)) for x in [5,10], t = (2x-15)/5 in [-1,1] */
DEVICE_FUNC slc_result slc_cheb_gamma_5_10(bool compute_err, slc_type t)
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
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * e + FABS(c[12]) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* Gamma(x) for x >= 0.5 */
DEVICE_FUNC slc_result slc_gamma_xgthalf(bool compute_err, slc_type x)
{
    if (x == SLC_TYPE(0.5)) {
        slc_type val = SLC_TYPE(M_SQRTPI);
        slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * val : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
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
        slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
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
        slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else if (x < SLC_TYPE(5.0)) {
        slc_result lg  = slc_lngamma_lanczos(compute_err, x);
        slc_type   val = exp(lg.x);
        slc_type   err = compute_err ? val * (lg.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON)) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else if (x < SLC_TYPE(10.0)) {
        const slc_type gamma_8 = SLC_TYPE(5040.0);
        slc_type       t       = (SLC_TYPE(2.0)*x - SLC_TYPE(15.0)) / SLC_TYPE(5.0);
        slc_result     c       = slc_cheb_gamma_5_10(compute_err, t);
        slc_type       val     = exp(c.x) * gamma_8;
        slc_type       err     = compute_err ? val * c.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * val : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else if (x < SLC_TYPE(171.0)) {
        slc_type   p     = pow(x, SLC_TYPE(0.5)*x);
        slc_type   e     = exp(-x);
        slc_type   q     = (p * e) * p;
        slc_type   pre   = SLC_TYPE(M_SQRT2) * SLC_TYPE(M_SQRTPI) * q / sqrt(x);
        slc_result gstar = slc_gammastar_ser(compute_err, x);
        slc_type   val   = pre * gstar.x;
        slc_type   err   = compute_err ? (x + SLC_TYPE(2.5)) * SLC_TYPE(SLC_EPSILON) * val : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
}

DEVICE_FUNC slc_result slc_sf_lngamma_gsl(bool compute_err, slc_type x)
{
    if (FABS(x - SLC_TYPE(1.0)) < SLC_TYPE(0.01)) {
        slc_result r = slc_lngamma_1_pade(compute_err, x - SLC_TYPE(1.0));
        if (compute_err)
            r.y /= SLC_TYPE(SLC_EPSILON) + FABS(x - SLC_TYPE(1.0));
        return r;
    }
    else if (FABS(x - SLC_TYPE(2.0)) < SLC_TYPE(0.01)) {
        slc_result r = slc_lngamma_2_pade(compute_err, x - SLC_TYPE(2.0));
        if (compute_err)
            r.y /= SLC_TYPE(SLC_EPSILON) + FABS(x - SLC_TYPE(2.0));
        return r;
    }
    else if (x >= SLC_TYPE(0.5)) {
        return slc_lngamma_lanczos(compute_err, x);
    }
    else if (x == SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (FABS(x) < SLC_TYPE(0.02)) {
        return slc_lngamma_sgn_0(compute_err, x);
    }
    else if (x > -SLC_TYPE(0.5) / (SLC_TYPE(SLC_EPSILON) * SLC_TYPE(M_PI))) {
        slc_type z  = SLC_TYPE(1.0) - x;
        slc_type s  = sin(SLC_TYPE(M_PI) * z);
        slc_type as = FABS(s);
        if (s == SLC_TYPE(0.0)) {
            return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
        }
        else if (as < SLC_TYPE(M_PI) * SLC_TYPE(0.015)) {
            if (x < SLC_TYPE(-2147483646.0)) {
                return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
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
                              ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) + lg_z.y
                              : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        }
    }
    else {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
}

DEVICE_FUNC slc_type slc_sf_lngamma_gpu(slc_type x)
{
#if USL_OPENCL
    return lgamma(x);
#else
    return slc_sf_lngamma_gsl(false, x).x;
#endif
}

DEVICE_FUNC slc_result slc_sf_lngamma_r(bool compute_err, bool gpu, slc_type x)
{
    if (SLC_SF_LNGAMMA_USE_GPU_IMPL || gpu)
        return SLC_RESULT(slc_sf_lngamma_gpu(x), SLC_TYPE(0.0));
    return slc_sf_lngamma_gsl(compute_err, x);
}

DEVICE_FUNC slc_type slc_sf_lngamma(bool gpu, slc_type x)
{
    return slc_sf_lngamma_r(false, gpu, x).x;
}

DEVICE_FUNC slc_result slc_sf_gamma_gsl(bool compute_err, slc_type x)
{
    if (x >= SLC_TYPE(0.5)) {
        return slc_gamma_xgthalf(compute_err, x);
    }

    int      rint_x = int(floor(x + SLC_TYPE(0.5)));
    slc_type f_x    = x - SLC_TYPE(rint_x);
    slc_type sgn    = SLC_IS_ODD(rint_x) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);

    if (FABS(f_x) < SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (x > SLC_TYPE(-169.0)) {
        slc_result lg  = slc_sf_lngamma_gsl(compute_err, x);
        slc_type   ag  = exp(lg.x);
        slc_type   val = sgn * ag;
        slc_type   err = compute_err
                         ? ag * lg.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val)
                         : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
}

DEVICE_FUNC slc_type slc_sf_gamma_gpu(slc_type x)
{
#if USL_OPENCL
    return tgamma(x);
#else
    return slc_sf_gamma_gsl(false, x).x;
#endif
}

DEVICE_FUNC slc_result slc_sf_gamma_r(bool compute_err, bool gpu, slc_type x)
{
    if (SLC_SF_GAMMA_USE_GPU_IMPL || gpu)
        return SLC_RESULT(slc_sf_gamma_gpu(x), SLC_TYPE(0.0));
    return slc_sf_gamma_gsl(compute_err, x);
}

DEVICE_FUNC slc_type slc_sf_gamma(bool gpu, slc_type x) { return slc_sf_gamma_r(false, gpu, x).x; }

/* Chebyshev eval of Gamma*(x) directly on [0.5, 2); t = 4/3*(x-0.5) - 1 */
DEVICE_FUNC slc_result slc_gammastar_cheb_a(bool compute_err, slc_type t)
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
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * e + FABS(c[18]) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* Chebyshev eval of x²(Gamma*(x) - 1 - 1/(12x)) on [2, 10); t = 0.25*(x-2) - 1 */
DEVICE_FUNC slc_result slc_gammastar_cheb_b(bool compute_err, slc_type t)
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
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * e + FABS(c[19]) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_result slc_sf_gammastar_gsl(bool compute_err, slc_type x)
{
    if (x <= SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (x < SLC_TYPE(0.5)) {
        slc_result lg    = slc_sf_lngamma_gsl(compute_err, x);
        slc_type   lx    = log(x);
        slc_type   c     = SLC_TYPE(0.5) * (SLC_TYPE(M_LN2) + SLC_TYPE(M_LNPI));
        slc_type   lnr   = lg.x - (x - SLC_TYPE(0.5)) * lx + x - c;
        slc_type   lnerr = compute_err
                           ? lg.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * ((x + SLC_TYPE(0.5)) * FABS(lx) + c)
                           : SLC_TYPE(0.0);
        slc_type   val   = exp(lnr);
        slc_type   err   = compute_err ? val * lnerr + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * val : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else if (x < SLC_TYPE(2.0)) {
        slc_type   t   = SLC_TYPE(4.0/3.0) * (x - SLC_TYPE(0.5)) - SLC_TYPE(1.0);
        slc_result ch  = slc_gammastar_cheb_a(compute_err, t);
        slc_type   err = compute_err ? ch.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(ch.x) : SLC_TYPE(0.0);
        return SLC_RESULT(ch.x, err);
    }
    else if (x < SLC_TYPE(10.0)) {
        slc_type   t   = SLC_TYPE(0.25) * (x - SLC_TYPE(2.0)) - SLC_TYPE(1.0);
        slc_result ch  = slc_gammastar_cheb_b(compute_err, t);
        slc_type   val = ch.x / (x * x) + SLC_TYPE(1.0) + SLC_TYPE(1.0) / (SLC_TYPE(12.0) * x);
        slc_type   err = compute_err ? ch.y / (x * x) + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else {
        return slc_gammastar_ser(compute_err, x);
    }
}

DEVICE_FUNC slc_type slc_sf_gammastar_gpu(slc_type x)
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

DEVICE_FUNC slc_result slc_sf_gammastar_r(bool compute_err, bool gpu, slc_type x)
{
    if (SLC_SF_GAMMASTAR_USE_GPU_IMPL || gpu)
        return SLC_RESULT(slc_sf_gammastar_gpu(x), SLC_TYPE(0.0));
    return slc_sf_gammastar_gsl(compute_err, x);
}

DEVICE_FUNC slc_type slc_sf_gammastar(bool gpu, slc_type x) { return slc_sf_gammastar_r(false, gpu, x).x; }

DEVICE_FUNC slc_result slc_sf_gammainv_gsl(bool compute_err, slc_type x)
{
    if (x <= SLC_TYPE(0.0) && x == floor(x)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if (x < SLC_TYPE(0.5)) {
        slc_type sgn = (x > SLC_TYPE(0.0))
                       ? SLC_TYPE(1.0)
                       : (SLC_IS_ODD(int(floor(-x))) ? SLC_TYPE(1.0) : SLC_TYPE(-1.0));
        slc_result lg  = slc_sf_lngamma_gsl(compute_err, x);
        slc_type   val = sgn * exp(-lg.x);
        slc_type   err = compute_err
                         ? FABS(val) * (lg.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON))
                         : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else {
        slc_result g = slc_gamma_xgthalf(compute_err, x);
        if (g.x == SLC_TYPE(0.0)) {
            return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
        }
        slc_type val = SLC_TYPE(1.0) / g.x;
        slc_type err = compute_err
                       ? (FABS(g.y / g.x) + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON)) * FABS(val)
                       : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_type slc_sf_gammainv_gpu(slc_type x)
{
#if USL_OPENCL
    if (x <= SLC_TYPE(0.0) && x == floor(x)) return SLC_TYPE(0.0);
    return SLC_TYPE(1.0) / tgamma(x);
#else
    return slc_sf_gammainv_gsl(false, x).x;
#endif
}

DEVICE_FUNC slc_result slc_sf_gammainv_r(bool compute_err, bool gpu, slc_type x)
{
    if (SLC_SF_GAMMAINV_USE_GPU_IMPL || gpu)
        return SLC_RESULT(slc_sf_gammainv_gpu(x), SLC_TYPE(0.0));
    return slc_sf_gammainv_gsl(compute_err, x);
}

DEVICE_FUNC slc_type slc_sf_gammainv(bool gpu, slc_type x) { return slc_sf_gammainv_r(false, gpu, x).x; }




/* 171! overflows double; 35! overflows float. */
#ifdef SLC_DOUBLE
#  define SLC_SF_FACT_NMAX      170
#  define SLC_SF_FACT_EXACT_MAX  17   /* n! exactly representable as double for n <= 17 */
#else
#  define SLC_SF_FACT_NMAX       34
#  define SLC_SF_FACT_EXACT_MAX  13   /* n! exactly representable as float  for n <= 13 */
#endif

DEVICE_FUNC slc_result slc_sf_fact_r(bool compute_err, slc_uint_type n)
{
    if (n > UINT(SLC_SF_FACT_NMAX)) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    }

#ifdef SLC_DOUBLE
    const slc_type table[171] = slc_type[171](
        SLC_TYPE(1.0),
        SLC_TYPE(1.0),
        SLC_TYPE(2.0),
        SLC_TYPE(6.0),
        SLC_TYPE(24.0),
        SLC_TYPE(120.0),
        SLC_TYPE(720.0),
        SLC_TYPE(5040.0),
        SLC_TYPE(40320.0),
        SLC_TYPE(362880.0),
        SLC_TYPE(3628800.0),
        SLC_TYPE(39916800.0),
        SLC_TYPE(479001600.0),
        SLC_TYPE(6227020800.0),
        SLC_TYPE(87178291200.0),
        SLC_TYPE(1307674368000.0),
        SLC_TYPE(20922789888000.0),
        SLC_TYPE(355687428096000.0),
        SLC_TYPE(6402373705728000.0),
        SLC_TYPE(121645100408832000.0),
        SLC_TYPE(2432902008176640000.0),
        SLC_TYPE(51090942171709440000.0),
        SLC_TYPE(1124000727777607680000.0),
        SLC_TYPE(25852016738884976640000.0),
        SLC_TYPE(620448401733239439360000.0),
        SLC_TYPE(15511210043330985984000000.0),
        SLC_TYPE(403291461126605635584000000.0),
        SLC_TYPE(10888869450418352160768000000.0),
        SLC_TYPE(304888344611713860501504000000.0),
        SLC_TYPE(8841761993739701954543616000000.0),
        SLC_TYPE(265252859812191058636308480000000.0),
        SLC_TYPE(8222838654177922817725562880000000.0),
        SLC_TYPE(263130836933693530167218012160000000.0),
        SLC_TYPE(8683317618811886495518194401280000000.0),
        SLC_TYPE(2.95232799039604140847618609644e38),
        SLC_TYPE(1.03331479663861449296666513375e40),
        SLC_TYPE(3.71993326789901217467999448151e41),
        SLC_TYPE(1.37637530912263450463159795816e43),
        SLC_TYPE(5.23022617466601111760007224100e44),
        SLC_TYPE(2.03978820811974433586402817399e46),
        SLC_TYPE(8.15915283247897734345611269600e47),
        SLC_TYPE(3.34525266131638071081700620534e49),
        SLC_TYPE(1.40500611775287989854314260624e51),
        SLC_TYPE(6.04152630633738356373551320685e52),
        SLC_TYPE(2.65827157478844876804362581101e54),
        SLC_TYPE(1.19622220865480194561963161496e56),
        SLC_TYPE(5.50262215981208894985030542880e57),
        SLC_TYPE(2.58623241511168180642964355154e59),
        SLC_TYPE(1.24139155925360726708622890474e61),
        SLC_TYPE(6.08281864034267560872252163321e62),
        SLC_TYPE(3.04140932017133780436126081661e64),
        SLC_TYPE(1.55111875328738228022424301647e66),
        SLC_TYPE(8.06581751709438785716606368564e67),
        SLC_TYPE(4.27488328406002556429801375339e69),
        SLC_TYPE(2.30843697339241380472092742683e71),
        SLC_TYPE(1.26964033536582759259651008476e73),
        SLC_TYPE(7.10998587804863451854045647464e74),
        SLC_TYPE(4.05269195048772167556806019054e76),
        SLC_TYPE(2.35056133128287857182947491052e78),
        SLC_TYPE(1.38683118545689835737939019720e80),
        SLC_TYPE(8.32098711274139014427634118320e81),
        SLC_TYPE(5.07580213877224798800856812177e83),
        SLC_TYPE(3.14699732603879375256531223550e85),
        SLC_TYPE(1.982608315404440064116146708360e87),
        SLC_TYPE(1.268869321858841641034333893350e89),
        SLC_TYPE(8.247650592082470666723170306800e90),
        SLC_TYPE(5.443449390774430640037292402480e92),
        SLC_TYPE(3.647111091818868528824985909660e94),
        SLC_TYPE(2.480035542436830599600990418570e96),
        SLC_TYPE(1.711224524281413113724683388810e98),
        SLC_TYPE(1.197857166996989179607278372170e100),
        SLC_TYPE(8.504785885678623175211676442400e101),
        SLC_TYPE(6.123445837688608686152407038530e103),
        SLC_TYPE(4.470115461512684340891257138130e105),
        SLC_TYPE(3.307885441519386412259530282210e107),
        SLC_TYPE(2.480914081139539809194647711660e109),
        SLC_TYPE(1.885494701666050254987932260860e111),
        SLC_TYPE(1.451830920282858696340707840860e113),
        SLC_TYPE(1.132428117820629783145752115870e115),
        SLC_TYPE(8.946182130782975286851441715400e116),
        SLC_TYPE(7.156945704626380229481153372320e118),
        SLC_TYPE(5.797126020747367985879734231580e120),
        SLC_TYPE(4.753643337012841748421382069890e122),
        SLC_TYPE(3.945523969720658651189747118010e124),
        SLC_TYPE(3.314240134565353266999387579130e126),
        SLC_TYPE(2.817104114380550276949479442260e128),
        SLC_TYPE(2.422709538367273238176552320340e130),
        SLC_TYPE(2.107757298379527717213600518700e132),
        SLC_TYPE(1.854826422573984391147968456460e134),
        SLC_TYPE(1.650795516090846108121691926250e136),
        SLC_TYPE(1.485715964481761497309522733620e138),
        SLC_TYPE(1.352001527678402962551665687590e140),
        SLC_TYPE(1.243841405464130725547532432590e142),
        SLC_TYPE(1.156772507081641574759205162310e144),
        SLC_TYPE(1.087366156656743080273652852570e146),
        SLC_TYPE(1.032997848823905926259970209940e148),
        SLC_TYPE(9.916779348709496892095714015400e149),
        SLC_TYPE(9.619275968248211985332842594960e151),
        SLC_TYPE(9.426890448883247745626185743100e153),
        SLC_TYPE(9.332621544394415268169923885600e155),
        SLC_TYPE(9.33262154439441526816992388563e157),
        SLC_TYPE(9.42594775983835942085162312450e159),
        SLC_TYPE(9.61446671503512660926865558700e161),
        SLC_TYPE(9.90290071648618040754671525458e163),
        SLC_TYPE(1.02990167451456276238485838648e166),
        SLC_TYPE(1.08139675824029090050410130580e168),
        SLC_TYPE(1.146280563734708354534347384148e170),
        SLC_TYPE(1.226520203196137939351751701040e172),
        SLC_TYPE(1.324641819451828974499891837120e174),
        SLC_TYPE(1.443859583202493582204882102460e176),
        SLC_TYPE(1.588245541522742940425370312710e178),
        SLC_TYPE(1.762952551090244663872161047110e180),
        SLC_TYPE(1.974506857221074023536820372760e182),
        SLC_TYPE(2.231192748659813646596607021220e184),
        SLC_TYPE(2.543559733472187557120132004190e186),
        SLC_TYPE(2.925093693493015690688151804820e188),
        SLC_TYPE(3.393108684451898201198256093590e190),
        SLC_TYPE(3.96993716080872089540195962950e192),
        SLC_TYPE(4.68452584975429065657431236281e194),
        SLC_TYPE(5.57458576120760588132343171174e196),
        SLC_TYPE(6.68950291344912705758811805409e198),
        SLC_TYPE(8.09429852527344373968162284545e200),
        SLC_TYPE(9.87504420083360136241157987140e202),
        SLC_TYPE(1.21463043670253296757662432419e205),
        SLC_TYPE(1.50614174151114087979501416199e207),
        SLC_TYPE(1.88267717688892609974376770249e209),
        SLC_TYPE(2.37217324288004688567714730514e211),
        SLC_TYPE(3.01266001845765954480997707753e213),
        SLC_TYPE(3.85620482362580421735677065923e215),
        SLC_TYPE(4.97450422247728744039023415041e217),
        SLC_TYPE(6.46685548922047367250730439554e219),
        SLC_TYPE(8.47158069087882051098456875820e221),
        SLC_TYPE(1.11824865119600430744996307608e224),
        SLC_TYPE(1.48727070609068572890845089118e226),
        SLC_TYPE(1.99294274616151887673732419418e228),
        SLC_TYPE(2.69047270731805048359538766215e230),
        SLC_TYPE(3.65904288195254865768972722052e232),
        SLC_TYPE(5.01288874827499166103492629211e234),
        SLC_TYPE(6.91778647261948849222819828311e236),
        SLC_TYPE(9.61572319694108900419719561353e238),
        SLC_TYPE(1.34620124757175246058760738589e241),
        SLC_TYPE(1.89814375907617096942852641411e243),
        SLC_TYPE(2.69536413788816277658850750804e245),
        SLC_TYPE(3.85437071718007277052156573649e247),
        SLC_TYPE(5.55029383273930478955105466055e249),
        SLC_TYPE(8.04792605747199194484902925780e251),
        SLC_TYPE(1.17499720439091082394795827164e254),
        SLC_TYPE(1.72724589045463891120349865931e256),
        SLC_TYPE(2.55632391787286558858117801578e258),
        SLC_TYPE(3.80892263763056972698595524351e260),
        SLC_TYPE(5.71338395644585459047893286526e262),
        SLC_TYPE(8.62720977423324043162318862650e264),
        SLC_TYPE(1.31133588568345254560672467123e267),
        SLC_TYPE(2.00634390509568239477828874699e269),
        SLC_TYPE(3.08976961384735088795856467036e271),
        SLC_TYPE(4.78914290146339387633577523906e273),
        SLC_TYPE(7.47106292628289444708380937294e275),
        SLC_TYPE(1.17295687942641442819215807155e278),
        SLC_TYPE(1.85327186949373479654360975305e280),
        SLC_TYPE(2.94670227249503832650433950735e282),
        SLC_TYPE(4.71472363599206132240694321176e284),
        SLC_TYPE(7.59070505394721872907517857094e286),
        SLC_TYPE(1.22969421873944943411017892849e289),
        SLC_TYPE(2.00440157654530257759959165344e291),
        SLC_TYPE(3.28721858553429622726333031164e293),
        SLC_TYPE(5.42391066613158877498449501421e295),
        SLC_TYPE(9.00369170577843736647426172359e297),
        SLC_TYPE(1.50361651486499904020120170784e300),
        SLC_TYPE(2.52607574497319838753801886917e302),
        SLC_TYPE(4.26906800900470527493925188890e304),
        SLC_TYPE(7.25741561530799896739672821113e306)
    );
    slc_type err = (compute_err && n > UINT(SLC_SF_FACT_EXACT_MAX))
                   ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * table[n]
                   : SLC_TYPE(0.0);
#else
    const slc_type table[35] = slc_type[35](
        SLC_TYPE(1.0),
        SLC_TYPE(1.0),
        SLC_TYPE(2.0),
        SLC_TYPE(6.0),
        SLC_TYPE(24.0),
        SLC_TYPE(120.0),
        SLC_TYPE(720.0),
        SLC_TYPE(5040.0),
        SLC_TYPE(40320.0),
        SLC_TYPE(362880.0),
        SLC_TYPE(3628800.0),
        SLC_TYPE(39916800.0),
        SLC_TYPE(479001600.0),
        SLC_TYPE(6227020800.0),
        SLC_TYPE(87178291200.0),
        SLC_TYPE(1307674368000.0),
        SLC_TYPE(20922789888000.0),
        SLC_TYPE(355687428096000.0),
        SLC_TYPE(6402373705728000.0),
        SLC_TYPE(121645100408832000.0),
        SLC_TYPE(2432902008176640000.0),
        SLC_TYPE(51090942171709440000.0),
        SLC_TYPE(1124000727777607680000.0),
        SLC_TYPE(25852016738884976640000.0),
        SLC_TYPE(620448401733239439360000.0),
        SLC_TYPE(15511210043330985984000000.0),
        SLC_TYPE(403291461126605635584000000.0),
        SLC_TYPE(10888869450418352160768000000.0),
        SLC_TYPE(304888344611713860501504000000.0),
        SLC_TYPE(8841761993739701954543616000000.0),
        SLC_TYPE(265252859812191058636308480000000.0),
        SLC_TYPE(8222838654177922817725562880000000.0),
        SLC_TYPE(263130836933693530167218012160000000.0),
        SLC_TYPE(8683317618811886495518194401280000000.0),
        SLC_TYPE(2.95232799039604140847618609644e38)
    );
    slc_type err = (compute_err && n > UINT(SLC_SF_FACT_EXACT_MAX))
                   ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * table[n]
                   : SLC_TYPE(0.0);
#endif

    return SLC_RESULT(table[n], err);
}

DEVICE_FUNC slc_type slc_sf_fact(slc_uint_type n) { return slc_sf_fact_r(false, n).x; }
/* 298!! overflows double; 57!! overflows float. */
#ifdef SLC_DOUBLE
#  define SLC_SF_DOUBLEFACT_NMAX      297
#  define SLC_SF_DOUBLEFACT_EXACT_MAX  25   /* n!! exactly representable as double for n <= 25 */
#else
#  define SLC_SF_DOUBLEFACT_NMAX       56
#  define SLC_SF_DOUBLEFACT_EXACT_MAX  15   /* n!! exactly representable as float  for n <= 15 */
#endif

DEVICE_FUNC slc_result slc_sf_doublefact_r(bool compute_err, slc_uint_type n)
{
    if (n > UINT(SLC_SF_DOUBLEFACT_NMAX)) {
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    }

#ifdef SLC_DOUBLE
    const slc_type table[298] = slc_type[298](
        SLC_TYPE(1.0),
        SLC_TYPE(1.0),
        SLC_TYPE(2.0),
        SLC_TYPE(3.0),
        SLC_TYPE(8.0),
        SLC_TYPE(15.0),
        SLC_TYPE(48.0),
        SLC_TYPE(105.0),
        SLC_TYPE(384.0),
        SLC_TYPE(945.0),
        SLC_TYPE(3840.0),
        SLC_TYPE(10395.0),
        SLC_TYPE(46080.0),
        SLC_TYPE(135135.0),
        SLC_TYPE(645120.0),
        SLC_TYPE(2027025.0),
        SLC_TYPE(10321920.0),
        SLC_TYPE(34459425.0),
        SLC_TYPE(185794560.0),
        SLC_TYPE(654729075.0),
        SLC_TYPE(3715891200.0),
        SLC_TYPE(13749310575.0),
        SLC_TYPE(81749606400.0),
        SLC_TYPE(316234143225.0),
        SLC_TYPE(1961990553600.0),
        SLC_TYPE(7905853580625.0),
        SLC_TYPE(5.1011754393600000000000000000e13),
        SLC_TYPE(2.13458046676875000000000000000e14),
        SLC_TYPE(1.42832912302080000000000000000e15),
        SLC_TYPE(6.1902833536293750000000000000e15),
        SLC_TYPE(4.2849873690624000000000000000e16),
        SLC_TYPE(1.91898783962510625000000000000e17),
        SLC_TYPE(1.37119595809996800000000000000e18),
        SLC_TYPE(6.3326598707628506250000000000e18),
        SLC_TYPE(4.6620662575398912000000000000e19),
        SLC_TYPE(2.21643095476699771875000000000e20),
        SLC_TYPE(1.67834385271436083200000000000e21),
        SLC_TYPE(8.2007945326378915593750000000e21),
        SLC_TYPE(6.3777066403145711616000000000e22),
        SLC_TYPE(3.1983098677287777081562500000e23),
        SLC_TYPE(2.55108265612582846464000000000e24),
        SLC_TYPE(1.31130704576879886034406250000e25),
        SLC_TYPE(1.07145471557284795514880000000e26),
        SLC_TYPE(5.6386202968058350994794687500e26),
        SLC_TYPE(4.7144007485205310026547200000e27),
        SLC_TYPE(2.53737913356262579476576093750e28),
        SLC_TYPE(2.16862434431944426122117120000e29),
        SLC_TYPE(1.19256819277443412353990764062e30),
        SLC_TYPE(1.04093968527333324538616217600e31),
        SLC_TYPE(5.8435841445947272053455474391e31),
        SLC_TYPE(5.2046984263666662269308108800e32),
        SLC_TYPE(2.98022791374331087472622919392e33),
        SLC_TYPE(2.70644318171066643800402165760e34),
        SLC_TYPE(1.57952079428395476360490147278e35),
        SLC_TYPE(1.46147931812375987652217169510e36),
        SLC_TYPE(8.6873643685617511998269581003e36),
        SLC_TYPE(8.1842841814930553085241614926e37),
        SLC_TYPE(4.9517976900801981839013661172e38),
        SLC_TYPE(4.7468848252659720789440136657e39),
        SLC_TYPE(2.92156063714731692850180600912e40),
        SLC_TYPE(2.84813089515958324736640819942e41),
        SLC_TYPE(1.78215198865986332638610166557e42),
        SLC_TYPE(1.76584115499894161336717308364e43),
        SLC_TYPE(1.12275575285571389562324404931e44),
        SLC_TYPE(1.13013833919932263255499077353e45),
        SLC_TYPE(7.2979123935621403215510863205e45),
        SLC_TYPE(7.4589130387155293748629391053e46),
        SLC_TYPE(4.8896013036866340154392278347e47),
        SLC_TYPE(5.0720608663265599749067985916e48),
        SLC_TYPE(3.3738248995437774706530672060e49),
        SLC_TYPE(3.5504426064285919824347590141e50),
        SLC_TYPE(2.39541567867608200416367771623e51),
        SLC_TYPE(2.55631867662858622735302649017e52),
        SLC_TYPE(1.74865344543353986303948473285e53),
        SLC_TYPE(1.89167582070515380824123960272e54),
        SLC_TYPE(1.31149008407515489727961354964e55),
        SLC_TYPE(1.43767362373591689426334209807e56),
        SLC_TYPE(1.00984736473786927090530243322e57),
        SLC_TYPE(1.12138542651401517752540683649e58),
        SLC_TYPE(7.9777941814291672401518892225e58),
        SLC_TYPE(8.9710834121121214202032546920e59),
        SLC_TYPE(6.4620132869576254645230302702e60),
        SLC_TYPE(7.3562883979319395645666688474e61),
        SLC_TYPE(5.3634710281748291355541151243e62),
        SLC_TYPE(6.1792822542628292342360018318e63),
        SLC_TYPE(4.5589503739486047652209978556e64),
        SLC_TYPE(5.3141827386660331414429615754e65),
        SLC_TYPE(3.9662868253352861457422681344e66),
        SLC_TYPE(4.6764808100261091644698061863e67),
        SLC_TYPE(3.5299952745484046697106186396e68),
        SLC_TYPE(4.2088327290234982480228255677e69),
        SLC_TYPE(3.2122956998390482494366629620e70),
        SLC_TYPE(3.8721261107016183881809995223e71),
        SLC_TYPE(2.98743500085031487197609655470e72),
        SLC_TYPE(3.6397985440595212848901395509e73),
        SLC_TYPE(2.83806325080779912837729172696e74),
        SLC_TYPE(3.4942066022971404334945339689e75),
        SLC_TYPE(2.75292135328356515452597297515e76),
        SLC_TYPE(3.4243224702511976248246432895e77),
        SLC_TYPE(2.72539213975072950298071324540e78),
        SLC_TYPE(3.4243224702511976248246432895e79),
        SLC_TYPE(2.75264606114823679801052037785e80),
        SLC_TYPE(3.4928089196562215773211361553e81),
        SLC_TYPE(2.83522544298268390195083598919e82),
        SLC_TYPE(3.6325212764424704404139816015e83),
        SLC_TYPE(2.97698671513181809704837778865e84),
        SLC_TYPE(3.8504725530290186668388204976e85),
        SLC_TYPE(3.1853757851910453638417642339e86),
        SLC_TYPE(4.1585103572713401601859261374e87),
        SLC_TYPE(3.4720596058582394465875230149e88),
        SLC_TYPE(4.5743613929984741762045187512e89),
        SLC_TYPE(3.8539861625026457857121505465e90),
        SLC_TYPE(5.1232847601582910773490610013e91),
        SLC_TYPE(4.3550043636279897378547301176e92),
        SLC_TYPE(5.8405446265804518281779295415e93),
        SLC_TYPE(5.0082550181721881985329396352e94),
        SLC_TYPE(6.7750317668333241206863982681e95),
        SLC_TYPE(5.8596583712614601922835393732e96),
        SLC_TYPE(7.9945374848633224624099499564e97),
        SLC_TYPE(6.9729934618011376288174118541e98),
        SLC_TYPE(9.5934449818359869548919399477e99),
        SLC_TYPE(8.4373220887793765308690683435e100),
        SLC_TYPE(1.17040028778399040849681667362e102),
        SLC_TYPE(1.03779061691986331329689540625e103),
        SLC_TYPE(1.45129635685214810653605267528e104),
        SLC_TYPE(1.29723827114982914162111925781e105),
        SLC_TYPE(1.82863340963370661423542637086e106),
        SLC_TYPE(1.64749260436028300985882145742e107),
        SLC_TYPE(2.34065076433114446622134575470e108),
        SLC_TYPE(2.12526545962476508271787968008e109),
        SLC_TYPE(3.04284599363048780608774948111e110),
        SLC_TYPE(2.78409775210844225836042238090e111),
        SLC_TYPE(4.0165567115922439040358293151e112),
        SLC_TYPE(3.7028500103042282036193617666e113),
        SLC_TYPE(5.3821859935336068314080112822e114),
        SLC_TYPE(4.9988475139107080748861383849e115),
        SLC_TYPE(7.3197729512057052907148953438e116),
        SLC_TYPE(6.8484210940576700625940095873e117),
        SLC_TYPE(1.01012866726638733011865555744e119),
        SLC_TYPE(9.5193053207401613870056733264e119),
        SLC_TYPE(1.41418013417294226216611778042e121),
        SLC_TYPE(1.34222205022436275556779993902e122),
        SLC_TYPE(2.00813579052557801227588724819e123),
        SLC_TYPE(1.91937753182083874046195391280e124),
        SLC_TYPE(2.89171553835683233767727763739e125),
        SLC_TYPE(2.78309742114021617366983317355e126),
        SLC_TYPE(4.2219046860009752130088253506e127),
        SLC_TYPE(4.0911532090761177752946547651e128),
        SLC_TYPE(6.2484189352814433152530615189e129),
        SLC_TYPE(6.0958182815234154851890356000e130),
        SLC_TYPE(9.3726284029221649728795922783e131),
        SLC_TYPE(9.2046856051003573826354437561e132),
        SLC_TYPE(1.42463951724416907587769802630e134),
        SLC_TYPE(1.40831689758035467954322289468e135),
        SLC_TYPE(2.19394485655602037685165496051e136),
        SLC_TYPE(2.18289119124954975329199548675e137),
        SLC_TYPE(3.4225539762273917878885817384e138),
        SLC_TYPE(3.4271391702617931126684329142e139),
        SLC_TYPE(5.4076352824392790248639591467e140),
        SLC_TYPE(5.4491512807162510491428083336e141),
        SLC_TYPE(8.6522164519028464397823346347e142),
        SLC_TYPE(8.7731335619531641891199214170e143),
        SLC_TYPE(1.40165906520826112324473821082e145),
        SLC_TYPE(1.43002077059836576282654719098e146),
        SLC_TYPE(2.29872086694154824212137066574e147),
        SLC_TYPE(2.35953427148730350866380286512e148),
        SLC_TYPE(3.8158766391229700819214753051e149),
        SLC_TYPE(3.9404222333837968594685507847e150),
        SLC_TYPE(6.4106727537265897376280785126e151),
        SLC_TYPE(6.6593135744186166925018508262e152),
        SLC_TYPE(1.08981436813352025539677334714e154),
        SLC_TYPE(1.13874262122558345441781649128e155),
        SLC_TYPE(1.87448071318965483928245015709e156),
        SLC_TYPE(1.97002473472025937614282252992e157),
        SLC_TYPE(3.2615964409499994203514632733e158),
        SLC_TYPE(3.4475432857604539082499394274e159),
        SLC_TYPE(5.7404097360719989798185753611e160),
        SLC_TYPE(6.1021516157960034176023927864e161),
        SLC_TYPE(1.02179293302081581840770641427e163),
        SLC_TYPE(1.09228513922748461175082830877e164),
        SLC_TYPE(1.83922727943746847313387154568e165),
        SLC_TYPE(1.97703610200174714726899923887e166),
        SLC_TYPE(3.3473936485761926211036462131e167),
        SLC_TYPE(3.6179760666631972795022686071e168),
        SLC_TYPE(6.1592043133801944228307090322e169),
        SLC_TYPE(6.6932557233269149670791969232e170),
        SLC_TYPE(1.14561200228871616264651187999e172),
        SLC_TYPE(1.25163882026213309884380982464e173),
        SLC_TYPE(2.15375056430278638577544233437e174),
        SLC_TYPE(2.36559737029543155681480056857e175),
        SLC_TYPE(4.0921260721752941329733404353e176),
        SLC_TYPE(4.5182909772642742735162690860e177),
        SLC_TYPE(7.8568820585765647353088136358e178),
        SLC_TYPE(8.7203015861200493478863993359e179),
        SLC_TYPE(1.52423511936385355864990984535e181),
        SLC_TYPE(1.70045880929340962283784787050e182),
        SLC_TYPE(2.98750083395315297495382329688e183),
        SLC_TYPE(3.3499038543080169569905603049e184),
        SLC_TYPE(5.9152516512272428904085701278e185),
        SLC_TYPE(6.6663086700729537444112150067e186),
        SLC_TYPE(1.18305033024544857808171402556e188),
        SLC_TYPE(1.33992804268466370262665421635e189),
        SLC_TYPE(2.38976166709580612772506233164e190),
        SLC_TYPE(2.72005392664986731633210805920e191),
        SLC_TYPE(4.8751138008754445005591271565e192),
        SLC_TYPE(5.5761105496322279984808215214e193),
        SLC_TYPE(1.00427344298034156711518019425e195),
        SLC_TYPE(1.15425488377387119568553005492e196),
        SLC_TYPE(2.08888876139911045959957480403e197),
        SLC_TYPE(2.41239270708739079898275781478e198),
        SLC_TYPE(4.3866663989381319651591070885e199),
        SLC_TYPE(5.0901486119543945858536189892e200),
        SLC_TYPE(9.2997327657488397661373070276e201),
        SLC_TYPE(1.08420165434628604678682084470e203),
        SLC_TYPE(1.99014281187025170995338370390e204),
        SLC_TYPE(2.33103355684451500059166481610e205),
        SLC_TYPE(4.2987084736397436934993088004e206),
        SLC_TYPE(5.0583428183525975512839126509e207),
        SLC_TYPE(9.3711844725346412518284931849e208),
        SLC_TYPE(1.10777707721921886373117687056e210),
        SLC_TYPE(2.06166058395762107540226850068e211),
        SLC_TYPE(2.44818734065447368884590088393e212),
        SLC_TYPE(4.5768864963859187873930360715e213),
        SLC_TYPE(5.4594577696594763261263589712e214),
        SLC_TYPE(1.02522257519044580837604008002e216),
        SLC_TYPE(1.22837799817338217337843076851e217),
        SLC_TYPE(2.31700301993040752692985058084e218),
        SLC_TYPE(2.78841805585357753356903784452e219),
        SLC_TYPE(5.2827668854413291614000593243e220),
        SLC_TYPE(6.3854773479046925518730966640e221),
        SLC_TYPE(1.21503638365150570712201364459e223),
        SLC_TYPE(1.47504526736598397948268532937e224),
        SLC_TYPE(2.81888441007149324052307165546e225),
        SLC_TYPE(3.4368554729627426721946568174e226),
        SLC_TYPE(6.5961895195672941828239876738e227),
        SLC_TYPE(8.0766103614624452796574435210e228),
        SLC_TYPE(1.55670072661788142714646109101e230),
        SLC_TYPE(1.91415665566659953127881411447e231),
        SLC_TYPE(3.7049477293505577966085773966e232),
        SLC_TYPE(4.5748344070431728797563657336e233),
        SLC_TYPE(8.8918745504413387118605857518e234),
        SLC_TYPE(1.10253509209740466402128414180e236),
        SLC_TYPE(2.15183364120680396827026175195e237),
        SLC_TYPE(2.67916027379669333357172046456e238),
        SLC_TYPE(5.2504740845446016825794386748e239),
        SLC_TYPE(6.5639426708018986672507151382e240),
        SLC_TYPE(1.29161662479797201391454191399e242),
        SLC_TYPE(1.62129383968806897081092663913e243),
        SLC_TYPE(3.2032092294989705945080639467e244),
        SLC_TYPE(4.0370216608232917373192073314e245),
        SLC_TYPE(8.0080230737474264862701598667e246),
        SLC_TYPE(1.01329243686664622606712104019e248),
        SLC_TYPE(2.01802181458435147454008028642e249),
        SLC_TYPE(2.56362986527261495194981623168e250),
        SLC_TYPE(5.1257754090442527453318039275e251),
        SLC_TYPE(6.5372561564451681274720313908e252),
        SLC_TYPE(1.31219850471532870280494180544e254),
        SLC_TYPE(1.68007483220640820876031206743e255),
        SLC_TYPE(3.3854721421655480532367498580e256),
        SLC_TYPE(4.3513938154145972606892082546e257),
        SLC_TYPE(8.8022275696304249384155496309e258),
        SLC_TYPE(1.13571378582320988503988335446e260),
        SLC_TYPE(2.30618362324317133386487400329e261),
        SLC_TYPE(2.98692725671504199765489322224e262),
        SLC_TYPE(6.0883247653619723214032673687e263),
        SLC_TYPE(7.9153572302948612937854670389e264),
        SLC_TYPE(1.61949438758628463749326912007e266),
        SLC_TYPE(2.11340038048872796544071969939e267),
        SLC_TYPE(4.3402449587312428284819612418e268),
        SLC_TYPE(5.6850470235146782270355359914e269),
        SLC_TYPE(1.17186613885743556369012953528e271),
        SLC_TYPE(1.54064774337247779952663025366e272),
        SLC_TYPE(3.1874758976922247332371523360e273),
        SLC_TYPE(4.2059683394068643927077005925e274),
        SLC_TYPE(8.7336839596766957690697974006e275),
        SLC_TYPE(1.15664129333688770799461766294e277),
        SLC_TYPE(2.41049677287076803226326408256e278),
        SLC_TYPE(3.2038963825431789511450909263e279),
        SLC_TYPE(6.7011810285807351296918741495e280),
        SLC_TYPE(8.9388709072954692736948036845e281),
        SLC_TYPE(1.87633068800260583631372476186e283),
        SLC_TYPE(2.51182272495002686590823983534e284),
        SLC_TYPE(5.2912525401673484584047038284e285),
        SLC_TYPE(7.1084583116085760305203187340e286),
        SLC_TYPE(1.50271572140752696218693588728e288),
        SLC_TYPE(2.02591061880844416869829083919e289),
        SLC_TYPE(4.2977669632255271118546366376e290),
        SLC_TYPE(5.8143634759802347641640947085e291),
        SLC_TYPE(1.23775688540895180821413535163e293),
        SLC_TYPE(1.68035104455828784684342337075e294),
        SLC_TYPE(3.5894949676859602438209925197e295),
        SLC_TYPE(4.8898215396646176343143620089e296),
        SLC_TYPE(1.04813253056430039119572981576e298),
        SLC_TYPE(1.43271771112173296685410806860e299),
        SLC_TYPE(3.08150963985904315011544565835e300),
        SLC_TYPE(4.2265172478091122522196188024e301),
        SLC_TYPE(9.1212685339827677243417191487e302),
        SLC_TYPE(1.25527562259930633890922678431e304)
    );
    slc_type err = (compute_err && n > UINT(SLC_SF_DOUBLEFACT_EXACT_MAX))
                   ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * table[n]
                   : SLC_TYPE(0.0);
#else
    const slc_type table[57] = slc_type[57](
        SLC_TYPE(1.0),
        SLC_TYPE(1.0),
        SLC_TYPE(2.0),
        SLC_TYPE(3.0),
        SLC_TYPE(8.0),
        SLC_TYPE(15.0),
        SLC_TYPE(48.0),
        SLC_TYPE(105.0),
        SLC_TYPE(384.0),
        SLC_TYPE(945.0),
        SLC_TYPE(3840.0),
        SLC_TYPE(10395.0),
        SLC_TYPE(46080.0),
        SLC_TYPE(135135.0),
        SLC_TYPE(645120.0),
        SLC_TYPE(2027025.0),
        SLC_TYPE(10321920.0),
        SLC_TYPE(34459425.0),
        SLC_TYPE(185794560.0),
        SLC_TYPE(654729075.0),
        SLC_TYPE(3715891200.0),
        SLC_TYPE(13749310575.0),
        SLC_TYPE(81749606400.0),
        SLC_TYPE(316234143225.0),
        SLC_TYPE(1961990553600.0),
        SLC_TYPE(7905853580625.0),
        SLC_TYPE(5.1011754393600000000000000000e13),
        SLC_TYPE(2.13458046676875000000000000000e14),
        SLC_TYPE(1.42832912302080000000000000000e15),
        SLC_TYPE(6.1902833536293750000000000000e15),
        SLC_TYPE(4.2849873690624000000000000000e16),
        SLC_TYPE(1.91898783962510625000000000000e17),
        SLC_TYPE(1.37119595809996800000000000000e18),
        SLC_TYPE(6.3326598707628506250000000000e18),
        SLC_TYPE(4.6620662575398912000000000000e19),
        SLC_TYPE(2.21643095476699771875000000000e20),
        SLC_TYPE(1.67834385271436083200000000000e21),
        SLC_TYPE(8.2007945326378915593750000000e21),
        SLC_TYPE(6.3777066403145711616000000000e22),
        SLC_TYPE(3.1983098677287777081562500000e23),
        SLC_TYPE(2.55108265612582846464000000000e24),
        SLC_TYPE(1.31130704576879886034406250000e25),
        SLC_TYPE(1.07145471557284795514880000000e26),
        SLC_TYPE(5.6386202968058350994794687500e26),
        SLC_TYPE(4.7144007485205310026547200000e27),
        SLC_TYPE(2.53737913356262579476576093750e28),
        SLC_TYPE(2.16862434431944426122117120000e29),
        SLC_TYPE(1.19256819277443412353990764062e30),
        SLC_TYPE(1.04093968527333324538616217600e31),
        SLC_TYPE(5.8435841445947272053455474391e31),
        SLC_TYPE(5.2046984263666662269308108800e32),
        SLC_TYPE(2.98022791374331087472622919392e33),
        SLC_TYPE(2.70644318171066643800402165760e34),
        SLC_TYPE(1.57952079428395476360490147278e35),
        SLC_TYPE(1.46147931812375987652217169510e36),
        SLC_TYPE(8.6873643685617511998269581003e36),
        SLC_TYPE(8.1842841814930553085241614926e37)
    );
    slc_type err = (compute_err && n > UINT(SLC_SF_DOUBLEFACT_EXACT_MAX))
                   ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * table[n]
                   : SLC_TYPE(0.0);
#endif

    return SLC_RESULT(table[n], err);
}

DEVICE_FUNC slc_type slc_sf_doublefact(slc_uint_type n) { return slc_sf_doublefact_r(false, n).x; }
DEVICE_FUNC slc_result slc_sf_lnfact_r(bool compute_err, slc_uint_type n)
{
    if (n <= UINT(SLC_SF_FACT_NMAX)) {
        slc_type val = log(slc_sf_fact_r(false, n).x);
#ifdef SLC_DOUBLE
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#else
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#endif
        return SLC_RESULT(val, err);
    }
    return slc_sf_lngamma_r(compute_err, false, slc_type(n) + SLC_TYPE(1.0));
}

DEVICE_FUNC slc_type slc_sf_lnfact(slc_uint_type n) { return slc_sf_lnfact_r(false, n).x; }
DEVICE_FUNC slc_result slc_sf_lndoublefact_r(bool compute_err, slc_uint_type n)
{
    if (n <= UINT(SLC_SF_DOUBLEFACT_NMAX)) {
        slc_type val = log(slc_sf_doublefact_r(false, n).x);
#ifdef SLC_DOUBLE
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#else
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#endif
        return SLC_RESULT(val, err);
    }

    /* n > NMAX: use Gamma-function identity.
     * odd  n: (2k-1)!! = 2^k * Gamma(k+1/2) / sqrt(pi)  => ln = k*ln2 - ln(pi)/2 + lnGamma(k+1/2)
     *                    where k = (n+1)/2, so arg = 0.5*(n+2)
     * even n: (2k)!!   = 2^k * k!                        => ln = k*ln2 + lnGamma(k+1)
     *                    where k = n/2, so arg = 0.5*n + 1
     */
    slc_result lg = slc_sf_lngamma_r(compute_err, false,
                        SLC_IS_ODD(n) ? SLC_TYPE(0.5) * (slc_type(n) + SLC_TYPE(2.0))
                                      : SLC_TYPE(0.5) * slc_type(n) + SLC_TYPE(1.0));
    slc_type val;
    if (SLC_IS_ODD(n)) {
        val = SLC_TYPE(0.5) * (slc_type(n) + SLC_TYPE(1.0)) * SLC_TYPE(M_LN2)
              - SLC_TYPE(0.5) * SLC_TYPE(M_LNPI) + lg.x;
    } else {
        val = SLC_TYPE(0.5) * slc_type(n) * SLC_TYPE(M_LN2) + lg.x;
    }
#ifdef SLC_DOUBLE
    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) + lg.y : SLC_TYPE(0.0);
#else
    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) + lg.y : SLC_TYPE(0.0);
#endif
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_lndoublefact(slc_uint_type n) { return slc_sf_lndoublefact_r(false, n).x; }


/* ---- section 3c stubs ---- */

slc_vec2_result slc_sf_lngamma_sgn_r(bool compute_err, slc_type x)
{
    if (FABS(x - SLC_TYPE(1.0)) < SLC_TYPE(0.01)) {
        slc_result r = slc_lngamma_1_pade(compute_err, x - SLC_TYPE(1.0));
        if (compute_err) r.y /= SLC_TYPE(SLC_EPSILON) + FABS(x - SLC_TYPE(1.0));
        return slc_vec2_result(slc_vec2_type(r.x, SLC_TYPE(1.0)), slc_vec2_type(r.y, SLC_TYPE(0.0)));
    }
    else if (FABS(x - SLC_TYPE(2.0)) < SLC_TYPE(0.01)) {
        slc_result r = slc_lngamma_2_pade(compute_err, x - SLC_TYPE(2.0));
        if (compute_err) r.y /= SLC_TYPE(SLC_EPSILON) + FABS(x - SLC_TYPE(2.0));
        return slc_vec2_result(slc_vec2_type(r.x, SLC_TYPE(1.0)), slc_vec2_type(r.y, SLC_TYPE(0.0)));
    }
    else if (x >= SLC_TYPE(0.5)) {
        slc_result r = slc_lngamma_lanczos(compute_err, x);
        return slc_vec2_result(slc_vec2_type(r.x, SLC_TYPE(1.0)), slc_vec2_type(r.y, SLC_TYPE(0.0)));
    }
    else if (x == SLC_TYPE(0.0)) {
        return slc_vec2_result(slc_vec2_type(SLC_NAN, SLC_TYPE(0.0)), slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
    }
    else if (FABS(x) < SLC_TYPE(0.02)) {
        /* Γ(x) ≈ 1/x near 0; sign matches x */
        slc_result r  = slc_lngamma_sgn_0(compute_err, x);
        slc_type   sg = x > SLC_TYPE(0.0) ? SLC_TYPE(1.0) : SLC_TYPE(-1.0);
        return slc_vec2_result(slc_vec2_type(r.x, sg), slc_vec2_type(r.y, SLC_TYPE(0.0)));
    }
    else if (x > -SLC_TYPE(0.5) / (SLC_TYPE(SLC_EPSILON) * SLC_TYPE(M_PI))) {
        slc_type z  = SLC_TYPE(1.0) - x;
        slc_type s  = sin(SLC_TYPE(M_PI) * z);  /* == sin(pi*x) */
        slc_type as = FABS(s);
        if (s == SLC_TYPE(0.0)) {
            return slc_vec2_result(slc_vec2_type(SLC_NAN, SLC_TYPE(0.0)), slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
        }
        else if (as < SLC_TYPE(M_PI) * SLC_TYPE(0.015)) {
            if (x < SLC_TYPE(-2147483646.0)) {
                return slc_vec2_result(slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)), slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
            }
            else {
                int      N   = -int(x - SLC_TYPE(0.5));
                slc_type eps = x + SLC_TYPE(N);
                /* sign = (-1)^N * SGN(eps) */
                slc_type sgn_eps = eps > SLC_TYPE(0.0) ? SLC_TYPE(1.0) : SLC_TYPE(-1.0);
                slc_type sg      = SLC_IS_ODD(N) ? -sgn_eps : sgn_eps;
                slc_result r     = slc_lngamma_sgn_sing(compute_err, N, eps);
                return slc_vec2_result(slc_vec2_type(r.x, sg), slc_vec2_type(r.y, SLC_TYPE(0.0)));
            }
        }
        else {
            slc_result lg_z = slc_lngamma_lanczos(compute_err, z);
            slc_type   val  = SLC_TYPE(M_LNPI) - (log(as) + lg_z.x);
            slc_type   err  = compute_err
                              ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) + lg_z.y
                              : SLC_TYPE(0.0);
            slc_type sg = s > SLC_TYPE(0.0) ? SLC_TYPE(1.0) : SLC_TYPE(-1.0);
            return slc_vec2_result(slc_vec2_type(val, sg), slc_vec2_type(err, SLC_TYPE(0.0)));
        }
    }
    else {
        return slc_vec2_result(slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)), slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
    }
}
slc_vec2_type slc_sf_lngamma_sgn(slc_type x) { return slc_sf_lngamma_sgn_r(false, x).val; }

DEVICE_FUNC slc_result slc_sf_lnbeta_r(bool compute_err, slc_type a, slc_type b)
{
#ifdef SLC_DOUBLE
    slc_type eps = SLC_TYPE(SLC_EPSILON);
#else
    slc_type eps = SLC_TYPE(SLC_EPSILON);
#endif
    if (a == SLC_TYPE(0.0) || b == SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    }
    if ((a < SLC_TYPE(0.0) && a == floor(a)) || (b < SLC_TYPE(0.0) && b == floor(b))) {
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    }

    if (a > SLC_TYPE(0.0) && b > SLC_TYPE(0.0)) {
        slc_type xmax = max(a, b);
        slc_type xmin = min(a, b);
        slc_type rat  = xmin / xmax;
        if (rat < SLC_TYPE(0.2)) {
            /* min << max: use gammastar to avoid cancellation */
            slc_result gsx, gsy, gsxy;
            slc_type lnopr_val;
            if (compute_err) {
                gsx       = slc_sf_gammastar_r(true,  false, a);
                gsy       = slc_sf_gammastar_r(true,  false, b);
                gsxy      = slc_sf_gammastar_r(true,  false, a + b);
                lnopr_val = slc_sf_log_1plusx(false, rat);
            } else {
                gsx       = slc_sf_gammastar_r(false, SLC_SF_LNBETA_USE_GPU_IMPL, a);
                gsy       = slc_sf_gammastar_r(false, SLC_SF_LNBETA_USE_GPU_IMPL, b);
                gsxy      = slc_sf_gammastar_r(false, SLC_SF_LNBETA_USE_GPU_IMPL, a + b);
                lnopr_val = slc_sf_log_1plusx(SLC_SF_LNBETA_USE_GPU_IMPL, rat);
            }

            slc_type lnopr_err = eps * FABS(lnopr_val);

            slc_type lnpre_val = log(gsx.x * gsy.x / gsxy.x * SLC_TYPE(M_SQRT2) * SLC_TYPE(M_SQRTPI));
            slc_type lnpre_err = compute_err
                ? gsx.y / gsx.x + gsy.y / gsy.x + gsxy.y / gsxy.x
                : SLC_TYPE(0.0);

            slc_type t1 = xmin * log(rat);
            slc_type t2 = SLC_TYPE(0.5) * log(xmin);
            slc_type t3 = (a + b - SLC_TYPE(0.5)) * lnopr_val;
            slc_type lnpow_val = t1 - t2 - t3;
            slc_type lnpow_err = compute_err
                ? eps * (FABS(t1) + FABS(t2) + FABS(t3)) + FABS(a + b - SLC_TYPE(0.5)) * lnopr_err
                : SLC_TYPE(0.0);

            slc_type val = lnpre_val + lnpow_val;
            slc_type err = compute_err
                ? lnpre_err + lnpow_err + SLC_TYPE(2.0) * eps * FABS(val)
                : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        }
    }

    /* General fallback: lnΓ(a) + lnΓ(b) − lnΓ(a+b) */
    {
        slc_vec2_result lgx  = slc_sf_lngamma_sgn_r(compute_err, a);
        slc_vec2_result lgy  = slc_sf_lngamma_sgn_r(compute_err, b);
        slc_vec2_result lgxy = slc_sf_lngamma_sgn_r(compute_err, a + b);
        slc_type sgn = lgx.val.y * lgy.val.y * lgxy.val.y;
        if (sgn == SLC_TYPE(-1.0)) {
            return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
        }
        slc_type val = lgx.val.x + lgy.val.x - lgxy.val.x;
        slc_type err = compute_err
            ? lgx.err.x + lgy.err.x + lgxy.err.x
              + SLC_TYPE(2.0) * eps * (FABS(lgx.val.x) + FABS(lgy.val.x) + FABS(lgxy.val.x))
              + SLC_TYPE(2.0) * eps * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}
DEVICE_FUNC slc_type slc_sf_lnbeta(slc_type a, slc_type b) { return slc_sf_lnbeta_r(false, a, b).x; }

DEVICE_FUNC slc_result slc_sf_beta_r(bool compute_err, slc_type a, slc_type b)
{
#ifdef SLC_DOUBLE
    slc_type eps = SLC_TYPE(SLC_EPSILON);
#else
    slc_type eps = SLC_TYPE(SLC_EPSILON);
#endif

    if (a == SLC_TYPE(0.0) || b == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

    /* Fast path: all positive and small enough to use gamma directly */
    if (a > SLC_TYPE(0.0) && b > SLC_TYPE(0.0) && a < SLC_TYPE(50.0) && b < SLC_TYPE(50.0)) {
        slc_result gx  = slc_sf_gamma_r(compute_err, false, a);
        slc_result gy  = slc_sf_gamma_r(compute_err, false, b);
        slc_result gxy = slc_sf_gamma_r(compute_err, false, a + b);
        slc_type val = (gx.x * gy.x) / gxy.x;
        slc_type err = compute_err
            ? gx.y * FABS(gy.x / gxy.x)
              + gy.y * FABS(gx.x / gxy.x)
              + FABS((gx.x * gy.x) / (gxy.x * gxy.x)) * gxy.y
              + SLC_TYPE(2.0) * eps * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    if ((a < SLC_TYPE(0.0) && a == floor(a)) || (b < SLC_TYPE(0.0) && b == floor(b)))
        return SLC_RESULT(SLC_NAN, SLC_NAN);

    /* Infinity in denominator: Γ(a+b) has a pole */
    if ((a + b) < SLC_TYPE(0.0) && (a + b) == floor(a + b))
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));

    /* General fallback: sgn * exp(ln|Γ(a)| + ln|Γ(b)| − ln|Γ(a+b)|) */
    {
        slc_vec2_result lgx  = slc_sf_lngamma_sgn_r(compute_err, a);
        slc_vec2_result lgy  = slc_sf_lngamma_sgn_r(compute_err, b);
        slc_vec2_result lgxy = slc_sf_lngamma_sgn_r(compute_err, a + b);
        slc_type sgn     = lgx.val.y * lgy.val.y * lgxy.val.y;
        slc_type lnb_val = lgx.val.x + lgy.val.x - lgxy.val.x;
        slc_type lnb_err = compute_err
            ? lgx.err.x + lgy.err.x + lgxy.err.x
              + SLC_TYPE(2.0) * eps * (FABS(lgx.val.x) + FABS(lgy.val.x) + FABS(lgxy.val.x))
              + SLC_TYPE(2.0) * eps * FABS(lnb_val)
            : SLC_TYPE(0.0);
        slc_type exp_val = exp(lnb_val);
        slc_type val = sgn * exp_val;
        slc_type err = compute_err
            ? exp_val * lnb_err + eps * FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}
DEVICE_FUNC slc_type slc_sf_beta(slc_type a, slc_type b) { return slc_sf_beta_r(false, a, b).x; }

/* ---- lnpoch internal helpers ---- */
#ifdef SLC_DOUBLE
#define SLC_SF_LNPOCH_GAMMA_XMAX SLC_TYPE(171.0)
#else
#define SLC_SF_LNPOCH_GAMMA_XMAX SLC_TYPE(35.0)
#endif

/* ((a)_x - 1)/x for small x; uses Bernoulli expansion + backward recursion */
DEVICE_FUNC slc_result slc_lnpoch_pochrel_smallx(slc_type a, slc_type x)
{
    if (x == SLC_TYPE(0.0))
        return slc_sf_psi_r(true, a);

    /* Bernoulli numbers B_1 .. B_20; index 0 is unused (1-indexed like GSL) */
    const slc_type bern[21] = slc_type[21](
        SLC_TYPE( 0.0),
        SLC_TYPE( 0.833333333333333333333333333333333e-01),
        SLC_TYPE(-0.138888888888888888888888888888888e-02),
        SLC_TYPE( 0.330687830687830687830687830687830e-04),
        SLC_TYPE(-0.826719576719576719576719576719576e-06),
        SLC_TYPE( 0.208767569878680989792100903212014e-07),
        SLC_TYPE(-0.528419013868749318484768220217955e-09),
        SLC_TYPE( 0.133825365306846788328269809751291e-10),
        SLC_TYPE(-0.338968029632258286683019539124944e-12),
        SLC_TYPE( 0.858606205627784456413590545042562e-14),
        SLC_TYPE(-0.217486869855806187304151642386591e-15),
        SLC_TYPE( 0.550900282836022951520265260890225e-17),
        SLC_TYPE(-0.139544646858125233407076862640635e-18),
        SLC_TYPE( 0.353470703962946747169322997780379e-20),
        SLC_TYPE(-0.895351742703754685040261131811274e-22),
        SLC_TYPE( 0.226795245233768306031095073886816e-23),
        SLC_TYPE(-0.574472439520264523834847971943400e-24),
        SLC_TYPE( 0.145517247561486490186626486727132e-26),
        SLC_TYPE(-0.368599494066531017818178247990866e-28),
        SLC_TYPE( 0.933673425709504467203255515278562e-30),
        SLC_TYPE(-0.236502241570062993455963519636983e-31)
    );

#ifdef SLC_DOUBLE
    slc_type SQTBIG  = SLC_TYPE(1.0) / (SLC_TYPE(2.0) * SLC_TYPE(M_SQRT2) * SLC_TYPE(M_SQRT3)
                                         * sqrt(SLC_TYPE(SLC_DBL_MIN)));
    slc_type ALNEPS  = log(SLC_TYPE(SLC_EPSILON)) - SLC_TYPE(M_LN2);
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    slc_type SQTBIG  = SLC_TYPE(1.0) / (SLC_TYPE(2.0) * SLC_TYPE(M_SQRT2) * SLC_TYPE(M_SQRT3)
                                         * sqrt(SLC_TYPE(SLC_FLT_MIN)));
    slc_type ALNEPS  = log(SLC_TYPE(SLC_EPSILON)) - SLC_TYPE(M_LN2);
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    slc_type bp   = (a < SLC_TYPE(-0.5)) ? SLC_TYPE(1.0) - a - x : a;
    int      incr = (bp < SLC_TYPE(10.0)) ? INT(SLC_TYPE(11.0) - bp) : 0;
    slc_type b    = bp + SLC_TYPE(incr);

    slc_type var    = b + SLC_TYPE(0.5) * (x - SLC_TYPE(1.0));
    slc_type alnvar = log(var);
    slc_type q      = x * alnvar;
    slc_type poly1  = SLC_TYPE(0.0);

    if (var < SQTBIG) {
        int nterms = INT(SLC_TYPE(-0.5) * ALNEPS / alnvar + SLC_TYPE(1.0));
        if (nterms > 20) nterms = 20;
        slc_type var2 = (SLC_TYPE(1.0) / var) / var;
        slc_type rho  = SLC_TYPE(0.5) * (x + SLC_TYPE(1.0));
        slc_type term = var2;
        slc_type gbern[22]; /* 1-indexed: slots 1..nterms+1 ≤ 21 */

        gbern[1] = SLC_TYPE(1.0);
        gbern[2] = -rho / SLC_TYPE(12.0);
        poly1 = gbern[2] * term;

        for (int k = 2; k <= nterms; k++) {
            slc_type gbk = SLC_TYPE(0.0);
            for (int j = 1; j <= k; j++) {
                gbk += bern[k - j + 1] * gbern[j];
            }
            gbern[k + 1] = -rho * gbk / SLC_TYPE(k);
            term  *= (SLC_TYPE(2 * k - 2) - x) * (SLC_TYPE(2 * k - 1) - x) * var2;
            poly1 += gbern[k + 1] * term;
        }
    }

    /* exprel(q) = expm1(q)/q; q≠0 guaranteed since x≠0 and var≥9.5 → alnvar>0 */
    slc_type exprel = expm1(q) / q;
    poly1 *= (x - SLC_TYPE(1.0));
    slc_type dpoch1 = exprel * (alnvar + q * poly1) + poly1;

    /* Backward recursion: shift result from b down to bp */
    for (int i = incr - 1; i >= 0; i--) {
        slc_type binv = SLC_TYPE(1.0) / (bp + SLC_TYPE(i));
        dpoch1 = (dpoch1 - binv) / (SLC_TYPE(1.0) + x * binv);
    }

    if (bp == a) {
        slc_type val = dpoch1;
        slc_type err = SLC_TYPE(2.0) * eps_mach * SLC_TYPE(abs(incr) + 1) * FABS(val);
        return SLC_RESULT(val, err);
    } else {
        /* a < -0.5: reflection formula to map dpoch1(bp,x) → dpoch1(a,x) */
        slc_type sinpxx = sin(SLC_TYPE(M_PI) * x) / x;
        slc_type sinpx2 = sin(SLC_TYPE(0.5) * SLC_TYPE(M_PI) * x);
        slc_type t1     = sinpxx / tan(SLC_TYPE(M_PI) * b);
        slc_type t2     = SLC_TYPE(2.0) * sinpx2 * (sinpx2 / x);
        slc_type trig   = t1 - t2;
        slc_type val    = dpoch1 * (SLC_TYPE(1.0) + x * trig) + trig;
        slc_type err    = (FABS(dpoch1 * x) + SLC_TYPE(1.0)) * eps_mach * (FABS(t1) + FABS(t2));
        err += SLC_TYPE(2.0) * eps_mach * SLC_TYPE(abs(incr) + 1) * FABS(val);
        return SLC_RESULT(val, err);
    }
}

/* ln(Γ(a+x)/Γ(a)) for a>0 and a+x>0 */
DEVICE_FUNC slc_result slc_lnpoch_pos(bool compute_err, slc_type a, slc_type x)
{
#ifdef SLC_DOUBLE
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    slc_type absx = FABS(x);

    if (absx > SLC_TYPE(0.1) * a || absx * log(max(a, SLC_TYPE(2.0))) > SLC_TYPE(0.1)) {
        if (a < SLC_SF_LNPOCH_GAMMA_XMAX && a + x < SLC_SF_LNPOCH_GAMMA_XMAX) {
            /* Both args in range: use 1/Γ to avoid log subtraction */

            slc_result g1 = slc_sf_gammainv_r(compute_err, !compute_err, a);
            slc_result g2 = slc_sf_gammainv_r(compute_err, !compute_err, a + x);


            slc_type val = -log(g2.x / g1.x);
            slc_type err = compute_err
                ? g1.y / FABS(g1.x) + g2.y / FABS(g2.x)
                  + SLC_TYPE(2.0) * eps_mach * FABS(val)
                : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        } else {
            /* At least one arg large: subtract lnΓ values */
            slc_result lg1 = slc_sf_lngamma_r(compute_err, !compute_err, a);
            slc_result lg2 = slc_sf_lngamma_r(compute_err, !compute_err, a + x);
            slc_type val = lg2.x - lg1.x;
            slc_type err = compute_err
                ? lg2.y + lg1.y + SLC_TYPE(2.0) * eps_mach * FABS(val)
                : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        }
    } else if (absx < SLC_TYPE(0.1) * a && a > SLC_TYPE(15.0)) {
        /* x small, a large: Stirling expansion to avoid catastrophic cancellation */
        slc_type eps  = x / a;
        slc_type den  = SLC_TYPE(1.0) + eps;
        slc_type d3   = den * den * den;
        slc_type d5   = d3 * den * den;
        slc_type d7   = d5 * den * den;
        slc_type c1   = -eps / den;
        slc_type c3   = -eps * (SLC_TYPE(3.0) + eps * (SLC_TYPE(3.0) + eps)) / d3;
        slc_type c5   = -eps * (SLC_TYPE(5.0) + eps * (SLC_TYPE(10.0) + eps * (SLC_TYPE(10.0) + eps * (SLC_TYPE(5.0) + eps)))) / d5;
        slc_type c7   = -eps * (SLC_TYPE(7.0) + eps * (SLC_TYPE(21.0) + eps * (SLC_TYPE(35.0) + eps * (SLC_TYPE(35.0) + eps * (SLC_TYPE(21.0) + eps * (SLC_TYPE(7.0) + eps)))))) / d7;
        slc_type p8   = slc_pow_int(SLC_TYPE(1.0) + eps, 8);
        slc_type c8   = SLC_TYPE(1.0) / p8 - SLC_TYPE(1.0);
        slc_type c9   = SLC_TYPE(1.0) / (p8 * den) - SLC_TYPE(1.0);
        slc_type a4   = a * a * a * a;
        slc_type a6   = a4 * a * a;
        slc_type ser_1 = c1 + c3 / (SLC_TYPE(30.0) * a * a) + c5 / (SLC_TYPE(105.0) * a4) + c7 / (SLC_TYPE(140.0) * a6);
        slc_type ser_2 = c8 / (SLC_TYPE(99.0) * a6 * a * a) - SLC_TYPE(691.0 / 360360.0) * c9 / (a6 * a4);
        slc_type ser   = (ser_1 + ser_2) / (SLC_TYPE(12.0) * a);

        slc_type term1    = x * log(a / SLC_TYPE(M_E));
        slc_type lnopr    = slc_sf_log_1plusx(false, eps);
        slc_type lnopr_err = compute_err ? eps_mach * FABS(lnopr) : SLC_TYPE(0.0);
        slc_type term2    = (x + a - SLC_TYPE(0.5)) * lnopr;
        slc_type val      = term1 + term2 + ser;
        slc_type err      = SLC_TYPE(0.0);
        if (compute_err) {
            err  = eps_mach * FABS(term1);
            err += FABS((x + a - SLC_TYPE(0.5)) * lnopr_err);
            err += FABS(lnopr) * eps_mach * (FABS(x) + FABS(a) + SLC_TYPE(0.5));
            err += SLC_TYPE(2.0) * eps_mach * FABS(val);
        }
        return SLC_RESULT(val, err);
    } else {
        /* x and a both small: use pochrel expansion then log1p */
        slc_result pr  = slc_lnpoch_pochrel_smallx(a, x);
        slc_type   eps_p = x * pr.x;
        slc_type   val = slc_sf_log_1plusx(false, eps_p);
        slc_type   err = SLC_TYPE(0.0);
        if (compute_err) {
            err  = SLC_TYPE(2.0) * FABS(x * pr.y / (SLC_TYPE(1.0) + eps_p));
            err += SLC_TYPE(2.0) * eps_mach * FABS(val);
        }
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_result slc_sf_lnpoch_r(bool compute_err, slc_type a, slc_type x)
{
    if (a <= SLC_TYPE(0.0) || a + x <= SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    if (x == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    return slc_lnpoch_pos(compute_err, a, x);
}
DEVICE_FUNC slc_type slc_sf_lnpoch(slc_type a, slc_type x) { return slc_sf_lnpoch_r(false, a, x).x; }

/* Signed lnpoch: .val.x = ln|(a)_x|, .val.y = sign, .err.x = error.
 * Handles all real a, x (extends lnpoch_r which requires a>0 and a+x>0). */
slc_vec2_result slc_lnpoch_sgn(bool compute_err, slc_type a, slc_type x)
{
#ifdef SLC_DOUBLE
    slc_type eps_mach    = SLC_TYPE(SLC_EPSILON);
    slc_type neginf_sent = -SLC_TYPE(SLC_DBL_MAX);
#else
    slc_type eps_mach    = SLC_TYPE(SLC_EPSILON);
    slc_type neginf_sent = -SLC_TYPE(SLC_FLT_MAX);
#endif

    if (x == SLC_TYPE(0.0))
        return slc_vec2_result(slc_vec2_type(SLC_TYPE(0.0),  SLC_TYPE(1.0)),
                               slc_vec2_type(SLC_TYPE(0.0),  SLC_TYPE(0.0)));

    if (a > SLC_TYPE(0.0) && a + x > SLC_TYPE(0.0)) {
        slc_result r = slc_lnpoch_pos(compute_err, a, x);
        return slc_vec2_result(slc_vec2_type(r.x,            SLC_TYPE(1.0)),
                               slc_vec2_type(r.y,            SLC_TYPE(0.0)));
    }

    if (a <= SLC_TYPE(0.0) && a == floor(a)) {
        /* Γ(a) has a pole (a is a non-positive integer) */
        if (a + x < SLC_TYPE(0.0) && x == floor(x)) {
            /* Both a and a+x are negative integers.
             * AMS 6.1.17: poch(-a,-x) = (-1)^x * (a/(a+x)) / poch(a,x) */
            slc_result  rp  = slc_lnpoch_pos(compute_err, -a, -x);
            slc_type    f   = log(a / (a + x));
            slc_type    s   = (FMOD(x, SLC_TYPE(2.0)) == SLC_TYPE(0.0))
                                ? SLC_TYPE(1.0) : SLC_TYPE(-1.0);
            slc_type    val = f - rp.x;
            slc_type    err = compute_err
                ? rp.y + SLC_TYPE(2.0) * eps_mach * FABS(f)
                : SLC_TYPE(0.0);
            return slc_vec2_result(slc_vec2_type(val, s),
                                   slc_vec2_type(err, SLC_TYPE(0.0)));
        } else if (a + x == SLC_TYPE(0.0)) {
            /* Γ(0)/Γ(a): poch(-a,a) = (-1)^a * Γ(a+1) */
            slc_vec2_result lg = slc_sf_lngamma_sgn_r(compute_err, -a + SLC_TYPE(1.0));
            slc_type s = (FMOD(-a, SLC_TYPE(2.0)) == SLC_TYPE(0.0))
                           ? SLC_TYPE(1.0) : SLC_TYPE(-1.0);
            return slc_vec2_result(slc_vec2_type(lg.val.x, lg.val.y * s),
                                   slc_vec2_type(lg.err.x, SLC_TYPE(0.0)));
        } else {
            /* Γ(a+x) finite, Γ(a) = ∞ → poch = 0; signal via neginf_sent */
            return slc_vec2_result(slc_vec2_type(neginf_sent, SLC_TYPE(1.0)),
                                   slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
        }
    }

    if (a < SLC_TYPE(0.0) && a + x < SLC_TYPE(0.0)) {
        /* Both negative, non-integer: reflect to positive case */
        slc_type sin_1 = sin(SLC_TYPE(M_PI) * (SLC_TYPE(1.0) - a));
        slc_type sin_2 = sin(SLC_TYPE(M_PI) * (SLC_TYPE(1.0) - a - x));
        if (sin_1 == SLC_TYPE(0.0) || sin_2 == SLC_TYPE(0.0))
            return slc_vec2_result(slc_vec2_type(SLC_NAN, SLC_TYPE(0.0)),
                                   slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
        slc_result rp     = slc_lnpoch_pos(compute_err, SLC_TYPE(1.0) - a, -x);
        slc_type   lnterm = log(FABS(sin_1 / sin_2));
        slc_type   val    = lnterm - rp.x;
        slc_type   err    = SLC_TYPE(0.0);
        if (compute_err) {
            err  = rp.y;
            err += SLC_TYPE(2.0) * eps_mach * (FABS(SLC_TYPE(1.0) - a) + FABS(SLC_TYPE(1.0) - a - x)) * FABS(lnterm);
            err += SLC_TYPE(2.0) * eps_mach * FABS(val);
        }
        slc_type sgn = SLC_SIGN(sin_1 * sin_2) > SLC_TYPE(0.0) ? SLC_TYPE(1.0) : SLC_TYPE(-1.0);
        return slc_vec2_result(slc_vec2_type(val, sgn),
                               slc_vec2_type(err, SLC_TYPE(0.0)));
    }

    /* General: lnΓ(a+x) - lnΓ(a), tracking sign */
    {
        slc_vec2_result lg_apn = slc_sf_lngamma_sgn_r(compute_err, a + x);
        slc_vec2_result lg_a   = slc_sf_lngamma_sgn_r(compute_err, a);
        if (lg_apn.val.x != SLC_NAN && lg_a.val.x != SLC_NAN) {
            slc_type val = lg_apn.val.x - lg_a.val.x;
            slc_type err = compute_err
                ? lg_apn.err.x + lg_a.err.x + SLC_TYPE(2.0) * eps_mach * FABS(val)
                : SLC_TYPE(0.0);
            slc_type sgn = lg_a.val.y * lg_apn.val.y;
            return slc_vec2_result(slc_vec2_type(val, sgn),
                                   slc_vec2_type(err, SLC_TYPE(0.0)));
        }
        return slc_vec2_result(slc_vec2_type(SLC_NAN, SLC_TYPE(0.0)),
                               slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
    }
}

DEVICE_FUNC slc_result slc_sf_poch_r(bool compute_err, slc_type a, slc_type x)
{
#ifdef SLC_DOUBLE
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    if (x == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));

    slc_vec2_result ln    = slc_lnpoch_sgn(compute_err, a, x);
    slc_type        ev    = exp(ln.val.x);   /* underflows to 0 for neginf_sent */
    slc_type        val   = ln.val.y * ev;
    slc_type        err   = compute_err
        ? ev * (ln.err.x + SLC_TYPE(3.0) * eps_mach)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_poch(slc_type a, slc_type x) { return slc_sf_poch_r(false, a, x).x; }

DEVICE_FUNC slc_result slc_sf_pochrel_r(bool compute_err, slc_type a, slc_type x)
{
#ifdef SLC_DOUBLE
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    if (FABS(x) < SLC_TYPE(0.1)) {
        /* slc_lnpoch_pochrel_smallx handles x==0 internally (returns psi(a)) */
        return slc_lnpoch_pochrel_smallx(a, x);
    }

    slc_vec2_result ln  = slc_lnpoch_sgn(compute_err, a, x);
    slc_type        el  = ln.val.y * exp(ln.val.x);
    slc_type        val = (el - SLC_TYPE(1.0)) / x;
    slc_type        err = compute_err
        ? FABS(val) * (ln.err.x + SLC_TYPE(2.0) * eps_mach)
          + SLC_TYPE(2.0) * eps_mach * (FABS(el) + SLC_TYPE(1.0)) / FABS(x)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_pochrel(slc_type a, slc_type x) { return slc_sf_pochrel_r(false, a, x).x; }

/* series for P(a,x) = e^{-x} x^a / Γ(a+1) · Σ x^n/[(a+1)…(a+n)]; use for x < a+1 */
DEVICE_FUNC slc_result slc_gamma_inc_P_series(bool compute_err, slc_type a, slc_type x)
{
    if (x == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));

#ifdef SLC_DOUBLE
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    const int ITMAX = 300;

    slc_result lg   = slc_sf_lngamma_r(compute_err, false, a + SLC_TYPE(1.0));
    slc_type   ap   = a;
    slc_type   term = SLC_TYPE(1.0);
    slc_type   sum  = SLC_TYPE(1.0);

    for (int n = 1; n <= ITMAX; n++) {
        ap   += SLC_TYPE(1.0);
        term *= x / ap;
        sum  += term;
        if (FABS(term) < FABS(sum) * eps_mach * SLC_TYPE(3.0)) break;
    }

    slc_type val = exp(-x + a * log(x) - lg.x) * sum;
    slc_type err = compute_err
        ? FABS(val) * lg.y + SLC_TYPE(2.0) * eps_mach * FABS(val)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* Legendre CF with Lentz method for Q(a,x) = e^{-x} x^a / Γ(a) · h; use for x >= a */
DEVICE_FUNC slc_result slc_gamma_inc_Q_CF(bool compute_err, slc_type a, slc_type x)
{
#ifdef SLC_DOUBLE
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
    const slc_type FPMIN = SLC_TYPE(SLC_DBL_MIN) / eps_mach;
#else
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
    const slc_type FPMIN = SLC_TYPE(SLC_FLT_MIN) / eps_mach;
#endif
    const int ITMAX = 300;

    slc_result lg = slc_sf_lngamma_r(compute_err, !compute_err, a);

    slc_type b = x + SLC_TYPE(1.0) - a;
    slc_type c = SLC_TYPE(1.0) / FPMIN;
    slc_type d = SLC_TYPE(1.0) / b;
    slc_type h = d;

    for (int i = 1; i <= ITMAX; i++) {
        slc_type an = -SLC_TYPE(i) * (SLC_TYPE(i) - a);
        b += SLC_TYPE(2.0);
        d  = an * d + b;
        if (FABS(d) < FPMIN) d = FPMIN;
        c  = b + an / c;
        if (FABS(c) < FPMIN) c = FPMIN;
        d  = SLC_TYPE(1.0) / d;
        slc_type del = c * d;
        h *= del;
        if (FABS(del - SLC_TYPE(1.0)) <= eps_mach * SLC_TYPE(3.0)) break;
    }

    slc_type val = exp(-x + a * log(x) - lg.x) * h;
    slc_type err = compute_err
        ? FABS(val) * lg.y + SLC_TYPE(2.0) * eps_mach * FABS(val)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_result slc_sf_gamma_inc_r(bool compute_err, slc_type a, slc_type x)
{
    if (x < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    if (x == SLC_TYPE(0.0)) {
        if (a <= SLC_TYPE(0.0))
            return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
        return slc_sf_gamma_r(compute_err, false, a);
    }
    if (a == SLC_TYPE(0.0))
        return slc_sf_expint_E1_r(compute_err, x);
    if (a < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

#ifdef SLC_DOUBLE
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    slc_result Q = slc_sf_gamma_inc_Q_r(compute_err, a, x);
    slc_result G = slc_sf_gamma_r(compute_err, false, a);
    slc_type val = Q.x * G.x;
    slc_type err = compute_err
        ? FABS(G.x) * Q.y + FABS(Q.x) * G.y + SLC_TYPE(2.0) * eps_mach * FABS(val)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_gamma_inc(slc_type a, slc_type x) { return slc_sf_gamma_inc_r(false, a, x).x; }

DEVICE_FUNC slc_result slc_sf_gamma_inc_Q_r(bool compute_err, slc_type a, slc_type x)
{
    if (a <= SLC_TYPE(0.0) || x < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    if (x == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    if (x < a + SLC_TYPE(1.0)) {
        slc_result p = slc_gamma_inc_P_series(compute_err, a, x);
        return SLC_RESULT(SLC_TYPE(1.0) - p.x, p.y);
    }
    return slc_gamma_inc_Q_CF(compute_err, a, x);
}
DEVICE_FUNC slc_type slc_sf_gamma_inc_Q(slc_type a, slc_type x) { return slc_sf_gamma_inc_Q_r(false, a, x).x; }

DEVICE_FUNC slc_result slc_sf_gamma_inc_P_r(bool compute_err, slc_type a, slc_type x)
{
    if (a <= SLC_TYPE(0.0) || x < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    if (x == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    if (x < a + SLC_TYPE(1.0))
        return slc_gamma_inc_P_series(compute_err, a, x);
    slc_result q = slc_gamma_inc_Q_CF(compute_err, a, x);
    return SLC_RESULT(SLC_TYPE(1.0) - q.x, q.y);
}
DEVICE_FUNC slc_type slc_sf_gamma_inc_P(slc_type a, slc_type x) { return slc_sf_gamma_inc_P_r(false, a, x).x; }


/* ---- binomial coefficients ---- */

#ifndef SLC_SF_LNCHOOSE_USE_GPU_IMPL
#define SLC_SF_LNCHOOSE_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_CHOOSE_USE_GPU_IMPL
#define SLC_SF_CHOOSE_USE_GPU_IMPL false
#endif

DEVICE_FUNC slc_result slc_sf_lnchoose_r(bool compute_err, slc_uint_type n, slc_uint_type m)
{
    if (m > n)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    if (m == n || m == UINT(0))
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    /* use smaller half to reduce lnfact argument */
    if (m * UINT(2) > n) m = n - m;
    slc_result nf   = slc_sf_lnfact_r(compute_err, n);
    slc_result mf   = slc_sf_lnfact_r(compute_err, m);
    slc_result nmmf = slc_sf_lnfact_r(compute_err, n - m);
    slc_type val = nf.x - mf.x - nmmf.x;
    slc_type err = nf.y + mf.y + nmmf.y
                   + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val);
    return SLC_RESULT(val, compute_err ? err : SLC_TYPE(0.0));
}
DEVICE_FUNC slc_type slc_sf_lnchoose(slc_uint_type n, slc_uint_type m) { return slc_sf_lnchoose_r(false, n, m).x; }

DEVICE_FUNC slc_result slc_sf_choose_r(bool compute_err, slc_uint_type n, slc_uint_type m)
{
    if (m > n)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    if (m == n || m == UINT(0))
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    if (n <= UINT(SLC_SF_FACT_NMAX)) {
        slc_type val = (slc_sf_fact_r(false, n).x / slc_sf_fact_r(false, m).x)
                       / slc_sf_fact_r(false, n - m).x;
        slc_type err = compute_err ? SLC_TYPE(6.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    /* use larger half so the product loop runs at most n-m steps */
    if (m * UINT(2) < n) m = n - m;
    if (n - m < UINT(64)) {
        slc_type prod = SLC_TYPE(1.0);
        for (slc_uint_type k = n; k >= m + UINT(1); k--) {
            slc_type tk = slc_type(k) / slc_type(k - m);
            if (tk > SLC_TYPE(SLC_MAX) / prod)
                return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* overflow */
            prod *= tk;
        }
        slc_type err = compute_err
                       ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * prod * FABS(slc_type(n - m))
                       : SLC_TYPE(0.0);
        return SLC_RESULT(prod, err);
    }
    /* large n: exp(ln C(n,m)) — inline gsl_sf_exp_err_e */
    slc_result lc  = slc_sf_lnchoose_r(compute_err, n, m);
    slc_type   val = exp(lc.x);
    slc_type   err = compute_err
                     ? val * lc.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val)
                     : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_choose(slc_uint_type n, slc_uint_type m) { return slc_sf_choose_r(false, n, m).x; }

/* Lanczos accumulation for complex z = zr + i·zi; same coefficients as
 * slc_lngamma_lanczos.  GSL: lngamma_lanczos_complex (static in gamma.c) */
DEVICE_FUNC slc_vec2_type slc_lngamma_lanczos_complex(slc_type zr, slc_type zi)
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

    zr -= SLC_TYPE(1.0); /* Lanczos writes z! instead of Γ(z) */

    /* Ag(z) = c[0] + Σ c[k]/(z+k), accumulated in complex arithmetic */
    slc_type Ag_r = c[0], Ag_i = SLC_TYPE(0.0);
    for (int k = 1; k <= 8; k++) {
        slc_type R = zr + SLC_TYPE(k);
        slc_type a = c[k] / (R*R + zi*zi); /* c[k]/|z+k|² */
        Ag_r +=  a * R;
        Ag_i -=  a * zi;
    }

    /* log(z+7.5) and log(Ag(z)) */
    slc_vec2_type log1  = slc_sf_complex_log(false, zr + SLC_TYPE(7.5), zi);
    slc_vec2_type logAg = slc_sf_complex_log(false, Ag_r, Ag_i);

    /* ln Γ(z) = (z+0.5)·log(z+7.5) − (z+7.5) + ln√(2π) + log(Ag(z)) */
    slc_type yr = (zr+SLC_TYPE(0.5))*log1.x - zi*log1.y - (zr+SLC_TYPE(7.5)) + LogRootTwoPi + logAg.x;
    slc_type yi = zi*log1.x + (zr+SLC_TYPE(0.5))*log1.y - zi + logAg.y;
    yi = slc_sf_angle_restrict_symm(false, yi);
    return slc_vec2_type(yr, yi);
}

/* ln|Γ(zR + i·zI)| and arg(Γ(zR + i·zI)) for complex z.
 * GSL reference: gsl/specfunc/gamma.c : gsl_sf_lngamma_complex_e
 *
 * zR > 0.5: direct Lanczos.
 * zR ≤ 0.5: reflection  ln Γ(z) = ln π − ln sin(πz) − ln Γ(1−z).
 * .x = ln|Γ(z)|, .y = arg(Γ(z)) ∈ (−π, π] */
DEVICE_FUNC slc_vec2_type slc_sf_lngamma_complex(slc_type zR, slc_type zI)
{
    if (zR <= SLC_TYPE(0.5)) {
        slc_vec2_type lanc   = slc_lngamma_lanczos_complex(SLC_TYPE(1.0) - zR, -zI);
        slc_vec2_type lnsin  = slc_sf_complex_logsin(false, SLC_TYPE(M_PI)*zR, SLC_TYPE(M_PI)*zI);
        slc_type yr = log(SLC_TYPE(M_PI)) - lnsin.x - lanc.x;
        slc_type yi = slc_sf_angle_restrict_symm(false, -lnsin.y - lanc.y);
        return slc_vec2_type(yr, yi);
    }
    return slc_lngamma_lanczos_complex(zR, zI);
}

#endif
