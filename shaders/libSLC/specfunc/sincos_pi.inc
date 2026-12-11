#ifndef _SLC_SPECFUNC_SINCOS_PI_INC_
#define _SLC_SPECFUNC_SINCOS_PI_INC_

#ifndef SLC_SF_SIN_PI_USE_GPU_IMPL
#define SLC_SF_SIN_PI_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_COS_PI_USE_GPU_IMPL
#define SLC_SF_COS_PI_USE_GPU_IMPL false
#endif

/* -------------------------------------------------------------------------
 * slc_sin_pi_taylor: sin(π·x) for x reduced to (−½, ½)
 * |x| < 1/16: 6-term Horner Taylor in y=π·x; otherwise hardware sin(π·x)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_sin_pi_taylor(slc_type x)
{
    if (SLC_TYPE(16.0) * FABS(x) < SLC_TYPE(1.0)) {
        slc_type y = SLC_TYPE(M_PI) * x;
        slc_type a = y * y;
        return y * (SLC_TYPE(1.0) - a*(SLC_TYPE(1.0) - a*(SLC_TYPE(1.0) - a*(SLC_TYPE(1.0) - a*(SLC_TYPE(1.0) - a/SLC_TYPE(110.0))/SLC_TYPE(72.0))/SLC_TYPE(42.0))/SLC_TYPE(20.0))/SLC_TYPE(6.0));
    }
    return sin(SLC_TYPE(M_PI) * x);
}

/* -------------------------------------------------------------------------
 * slc_cos_pi_taylor: cos(π·x) for x reduced to (−½, ½)
 * |x| < 1/20: 5-term Horner Taylor in y=π·x; otherwise hardware cos(π·x)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_cos_pi_taylor(slc_type x)
{
    if (SLC_TYPE(20.0) * FABS(x) < SLC_TYPE(1.0)) {
        slc_type y = SLC_TYPE(M_PI) * x;
        slc_type a = y * y;
        return SLC_TYPE(1.0) - SLC_TYPE(0.5)*a*(SLC_TYPE(1.0) - a*(SLC_TYPE(1.0) - a*(SLC_TYPE(1.0) - a*(SLC_TYPE(1.0) - a/SLC_TYPE(90.0))/SLC_TYPE(56.0))/SLC_TYPE(30.0))/SLC_TYPE(12.0));
    }
    return cos(SLC_TYPE(M_PI) * x);
}

DEVICE_FUNC slc_type slc_sf_sin_pi_gpu(slc_type x) {
#if USL_OPENCL
    return sinpi(x);
#else
    return sin(SLC_TYPE(M_PI) * x);
#endif
}


/* -------------------------------------------------------------------------
 * slc_sf_sin_pi_gsl -- GSL port (sincos_pi.c : gsl_sf_sin_pi_e)
 *
 * sin(π·x) = (-1)^n · sin(π·f)  where x = n + f, n∈Z, f∈(-1,1)
 *
 *   modf → intx, fracx
 *   fracx == 0 or |intx| >= 2/ε                    → 0
 *   sign = (-1)^parity(intx)
 *   |fracx| == 0.5                                  → ±1 exactly
 *   |fracx| > 0.5: flip sign, fold fracx into (−½,½)
 *   fracx >  0.25 → cos_pi_taylor(fracx − ½)
 *   fracx < −0.25 → cos_pi_taylor(fracx + ½), flip sign
 *   otherwise     → sin_pi_taylor(fracx)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_sf_sin_pi_gsl(slc_type x)
{
    slc_type intx;
    slc_type fracx = modf(x, intx);

    if (fracx == SLC_TYPE(0.0)) return SLC_TYPE(0.0);
    if (FABS(intx) >= SLC_TYPE(2.0) / SLC_TYPE(SLC_DBL_EPSILON)) return SLC_TYPE(0.0);

    int      parity = INT(FMOD(FABS(intx), SLC_TYPE(2.0)));
    slc_type sign   = (parity == 1) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);

    if (FABS(fracx) == SLC_TYPE(0.5)) {
        if (fracx < SLC_TYPE(0.0)) sign = -sign;
        return sign;
    }
    if (FABS(fracx) > SLC_TYPE(0.5)) {
        sign  = -sign;
        fracx = (fracx > SLC_TYPE(0.0)) ? fracx - SLC_TYPE(1.0) : fracx + SLC_TYPE(1.0);
    }

    slc_type val;
    if (fracx > SLC_TYPE(0.25)) {
        val = slc_cos_pi_taylor(fracx - SLC_TYPE(0.5));
    } else if (fracx < SLC_TYPE(-0.25)) {
        val  = slc_cos_pi_taylor(fracx + SLC_TYPE(0.5));
        sign = -sign;
    } else {
        val = slc_sin_pi_taylor(fracx);
    }

    return sign * val;
}

DEVICE_FUNC slc_type slc_sf_cos_pi_gpu(slc_type x) {
#if USL_OPENCL
    return cospi(x);
#else
    return cos(SLC_TYPE(M_PI) * x);
#endif
}

/* -------------------------------------------------------------------------
 * slc_sf_cos_pi_gsl -- GSL port (sincos_pi.c : gsl_sf_cos_pi_e)
 *
 * cos(π·x) = (-1)^n · cos(π·f)  where x = n + f, n∈Z, f∈(-1,1)
 *
 *   modf → intx, fracx
 *   |fracx| == 0.5                                  → 0 exactly
 *   |intx| >= 2/ε                                   → 1 (even-integer limit)
 *   sign = (-1)^parity(intx)
 *   fracx == 0                                      → ±1 exactly
 *   |fracx| > 0.5: flip sign, fold fracx into (−½,½)
 *   fracx >  0.25 → sin_pi_taylor(fracx − ½), flip sign  [cos = −sin(f−½)]
 *   fracx < −0.25 → sin_pi_taylor(fracx + ½)              [cos =  sin(f+½)]
 *   otherwise     → cos_pi_taylor(fracx)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_sf_cos_pi_gsl(slc_type x)
{
    slc_type intx;
    slc_type fracx = modf(x, intx);

    if (FABS(fracx) == SLC_TYPE(0.5)) return SLC_TYPE(0.0);
    if (FABS(intx) >= SLC_TYPE(2.0) / SLC_TYPE(SLC_DBL_EPSILON)) return SLC_TYPE(1.0);

    int      parity = INT(FMOD(FABS(intx), SLC_TYPE(2.0)));
    slc_type sign   = (parity == 1) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);

    if (fracx == SLC_TYPE(0.0)) return sign;

    if (FABS(fracx) > SLC_TYPE(0.5)) {
        sign  = -sign;
        fracx = (fracx > SLC_TYPE(0.0)) ? fracx - SLC_TYPE(1.0) : fracx + SLC_TYPE(1.0);
    }

    slc_type val;
    if (fracx > SLC_TYPE(0.25)) {
        val  = slc_sin_pi_taylor(fracx - SLC_TYPE(0.5));
        sign = -sign;
    } else if (fracx < SLC_TYPE(-0.25)) {
        val = slc_sin_pi_taylor(fracx + SLC_TYPE(0.5));
    } else {
        val = slc_cos_pi_taylor(fracx);
    }

    return sign * val;
}

DEVICE_FUNC slc_type slc_sf_sin_pi(bool gpu, slc_type x) {
    if (SLC_SF_SIN_PI_USE_GPU_IMPL || gpu) return slc_sf_sin_pi_gpu(x);
    return slc_sf_sin_pi_gsl(x);
}

DEVICE_FUNC slc_type slc_sf_cos_pi(bool gpu, slc_type x) {
    if (SLC_SF_COS_PI_USE_GPU_IMPL || gpu) return slc_sf_cos_pi_gpu(x);
    return slc_sf_cos_pi_gsl(x);
}

#endif
