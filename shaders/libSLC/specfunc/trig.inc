#ifndef _SLC_SPECFUNC_TRIG_INC_
#define _SLC_SPECFUNC_TRIG_INC_

#ifndef SLC_SF_SIN_USE_GPU_IMPL
#define SLC_SF_SIN_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_COS_USE_GPU_IMPL
#define SLC_SF_COS_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_SINC_USE_GPU_IMPL
#define SLC_SF_SINC_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_LNSINH_USE_GPU_IMPL
#define SLC_SF_LNSINH_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_LNCOSH_USE_GPU_IMPL
#define SLC_SF_LNCOSH_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_ANGLE_RESTRICT_SYMM_USE_GPU_IMPL
#define SLC_SF_ANGLE_RESTRICT_SYMM_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_ANGLE_RESTRICT_POS_USE_GPU_IMPL
#define SLC_SF_ANGLE_RESTRICT_POS_USE_GPU_IMPL false
#endif

/* Trigonometric functions (gsl_sf_trig) */

/* -------------------------------------------------------------------------
 * Internal Chebyshev helpers for slc_sf_sin_gsl
 *
 * sin_cs: g(x) = (sin(x)/x - 1)/(x*x) expanded on (t+1)*PI/8, t in [-1,1]
 * cos_cs: g(x) = (2(cos(x)-1)/(x^2)+1)/(x^2) expanded on (t+1)*PI/8
 * Clenshaw recurrence for [-1,1]: y=x, y2=2x,
 *   d_{j} = y2*d_{j+1} - d_{j+2} + c[j]  (j = order downto 1)
 *   result = x*d_1 - d_2 + 0.5*c[0]
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_sin_cs(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.1821555255364833468288e-19); dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.5984137983099020336115e-17);  dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.3701981409132410797062e-16);  dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.0554678305790849834462e-13); dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.7400875016436622322022e-12); dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.0267376484747473727186e-10);  dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.7283335140973803627866e-09);  dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.6917531549379706526677e-07); dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.6495547521854042157541e-06); dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0006261928782647355874);      dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0025374284671667991990);      dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.3295190160663511504173);    /* j=0  */
}

DEVICE_FUNC slc_type slc_cheb_eval_cos_cs(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.7363121133079412079201377318e-18); dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.6896421502815579078577263149e-17); dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.77126739876261435667156490461e-14); dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.90748249201909353949854872638e-13); dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.0969994944584252706997438007e-11);  dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.4770883429007141617951330184e-10);  dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.43319375856259870334412701165e-7);  dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.16582269619760204299639757584e-6);  dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000210086507222940730213625768083); dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00084852883845000173671196530195);  dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.165391825637921473505668118136); /* j=0 */
}


/* -------------------------------------------------------------------------
 * slc_sf_sin -- GPU built-in version
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_sin_gpu(slc_type x) {
    return sin(x);
}


/* -------------------------------------------------------------------------
 * slc_sf_sin -- GSL algorithm port (gsl_sf_trig.c : gsl_sf_sin_e)
 *
 * Three-part Payne-Hanek pi reduction (P1+P2+P3) gives reduced argument z
 * in [-pi/8, pi/8], then evaluates via Chebyshev series on sin_cs/cos_cs.
 * Small-|x| path uses Taylor series x*(1 - x^2/6).
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_sin_gsl(slc_type x) {
    slc_type P1  = SLC_TYPE(7.85398125648498535156e-1);
    slc_type P2  = SLC_TYPE(3.77489470793079817668e-8);
    slc_type P3  = SLC_TYPE(2.69515142907905952645e-15);

    slc_type abs_x      = FABS(x);
    slc_type sgn_result = SLC_TYPE(SLC_SIGN(x));

    if (abs_x < SLC_TYPE(1.2207031250000000e-4)) {
        slc_type x2 = x * x;
        return x * (SLC_TYPE(1.0) - x2 / SLC_TYPE(6.0));
    }

    slc_type y      = floor(abs_x / (SLC_TYPE(0.25) * SLC_TYPE(M_PI)));
    int      octant = INT(FMOD(y, SLC_TYPE(8.0)));

    if (SLC_IS_ODD(octant)) {
        octant = (octant + 1) & 7;
        y += SLC_TYPE(1.0);
    }

    if (octant > 3) {
        octant    -= 4;
        sgn_result = -sgn_result;
    }

    slc_type z = ((abs_x - y * P1) - y * P2) - y * P3;
    slc_type t = SLC_TYPE(8.0) * FABS(z) / SLC_TYPE(M_PI) - SLC_TYPE(1.0);

    slc_type result;
    if (octant == 0) {
        result = z * (SLC_TYPE(1.0) + z * z * slc_cheb_eval_sin_cs(t));
    } else { /* octant == 2 */
        result = SLC_TYPE(1.0) - SLC_TYPE(0.5) * z * z *
                 (SLC_TYPE(1.0) - z * z * slc_cheb_eval_cos_cs(t));
    }

    return sgn_result * result;
}


/* -------------------------------------------------------------------------
 * slc_sf_cos -- GPU built-in version
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_cos_gpu(slc_type x) {
    return cos(x);
}


/* -------------------------------------------------------------------------
 * slc_sf_cos -- GSL algorithm port (gsl_sf_trig.c : gsl_sf_cos_e)
 *
 * Same Payne-Hanek range reduction as slc_sf_sin_gsl. Differences:
 *   - sgn_result starts at +1 (cos is even, no input sign)
 *   - extra sign flip when octant > 1
 *   - Chebyshev branches swapped: octant 0 uses cos_cs, octant 2 uses sin_cs
 * Small-|x| path: Taylor series 1 - x^2/2.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_cos_gsl(slc_type x) {
    slc_type P1  = SLC_TYPE(7.85398125648498535156e-1);
    slc_type P2  = SLC_TYPE(3.77489470793079817668e-8);
    slc_type P3  = SLC_TYPE(2.69515142907905952645e-15);

    slc_type abs_x      = FABS(x);
    slc_type sgn_result = SLC_TYPE(1.0);

    if (abs_x < SLC_TYPE(1.2207031250000000e-4)) {
        slc_type x2 = x * x;
        return SLC_TYPE(1.0) - SLC_TYPE(0.5) * x2;
    }

    slc_type y      = floor(abs_x / (SLC_TYPE(0.25) * SLC_TYPE(M_PI)));
    int      octant = INT(FMOD(y, SLC_TYPE(8.0)));

    if (SLC_IS_ODD(octant)) {
        octant = (octant + 1) & 7;
        y += SLC_TYPE(1.0);
    }

    if (octant > 3) {
        octant    -= 4;
        sgn_result = -sgn_result;
    }

    if (octant > 1) {
        sgn_result = -sgn_result;
    }

    slc_type z = ((abs_x - y * P1) - y * P2) - y * P3;
    slc_type t = SLC_TYPE(8.0) * FABS(z) / SLC_TYPE(M_PI) - SLC_TYPE(1.0);

    slc_type result;
    if (octant == 0) {
        result = SLC_TYPE(1.0) - SLC_TYPE(0.5) * z * z *
                 (SLC_TYPE(1.0) - z * z * slc_cheb_eval_cos_cs(t));
    } else { /* octant == 2 */
        result = z * (SLC_TYPE(1.0) + z * z * slc_cheb_eval_sin_cs(t));
    }

    return sgn_result * result;
}


/* -------------------------------------------------------------------------
 * Internal Chebyshev helper for slc_sf_sinc_gsl
 *
 * sinc_cs: sinc(x) expanded on [0,1], evaluated at t = 2*|x|-1 in [-1,1]
 * order=16, 17 coefficients
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_sinc_cs(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000000009925);  dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000002445383);  dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000004900690);  dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000945237101);  dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000001895374892);  dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000276434190426);  dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000554763755743);  dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000058413665922724);  dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000117382095601192);  dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000008359950146618018);  dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000016837282388837229);  dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000734421305768455295);  dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.001485679893925747818);  dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.033403684226353715020);  dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.068293048346633177859);  dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.532677564732557348781);  dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(1.133648177811747875422);  /* j=0  */
}


/* -------------------------------------------------------------------------
 * slc_sf_sinc -- GPU built-in version
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_sinc_gpu(slc_type x) {
    slc_type pix = SLC_TYPE(M_PI) * x;
    if (FABS(x) < SLC_TYPE(1.0e-9)) return SLC_TYPE(1.0);
    return sin(pix) / pix;
}


/* -------------------------------------------------------------------------
 * slc_sf_sinc -- GSL algorithm port (gsl_sf_trig.c : gsl_sf_sinc_e)
 *
 * Three branches on |x|:
 *   < 0.8   : Chebyshev series sinc_cs evaluated at t = 2*|x| - 1
 *   < 100   : sin(PI*|x|) / (PI*|x|) via GPU sin()
 *   >= 100  : sin(PI*|x|) / (PI*|x|) via slc_sf_sin_gsl for accuracy
 * sinc is even so |x| is used throughout; x=0 handled by Chebyshev branch.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_sinc_gsl(slc_type x) {
    slc_type ax  = FABS(x);

    if (ax < SLC_TYPE(0.8)) {
        return slc_cheb_eval_sinc_cs(SLC_TYPE(2.0) * ax - SLC_TYPE(1.0));
    } else if (ax < SLC_TYPE(100.0)) {
        slc_type pix = SLC_TYPE(M_PI) * ax;
        return sin(pix) / pix;
    } else {
        slc_type pix = SLC_TYPE(M_PI) * ax;
        return slc_sf_sin_gsl(pix) / pix;
    }
}


/* -------------------------------------------------------------------------
 * slc_sf_lnsinh -- GPU built-in version
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_lnsinh_gpu(slc_type x) {
    return log(sinh(x));
}


/* -------------------------------------------------------------------------
 * slc_sf_lnsinh -- GSL algorithm port (gsl_sf_trig.c : gsl_sf_lnsinh_e)
 *
 * Four branches on x:
 *   x <= 0        : domain error → SLC_NAN
 *   |x| < 1       : log(sinh_series(x)) — 8-term Taylor series for sinh(x)
 *   x < threshold : x + log(0.5*(1 - exp(-2x)))  where threshold = -0.5*SLC_LOG_EPSILON
 *   x >= threshold: x - ln(2)  (exp(-2x) negligible)
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_lnsinh_gsl(slc_type x) {
    if (x <= SLC_TYPE(0.0)) return SLC_TYPE(SLC_NAN);

    if (FABS(x) < SLC_TYPE(1.0)) {
        slc_type y = x * x;
        slc_type sinh_x = x * (SLC_TYPE(1.0) + y * (
                          SLC_TYPE(1.0/6.0) + y * (           // 1/3!
                          SLC_TYPE(1.0/120.0) + y * (         // 1/5!
                          SLC_TYPE(1.0/5040.0) + y * (        // 1/7!
                          SLC_TYPE(1.0/362880.0) + y * (      // 1/9!
                          SLC_TYPE(1.0/39916800.0) + y * (    // 1/11!
                          SLC_TYPE(1.0/6227020800.0) + y * (  // 1/13!
                          SLC_TYPE(1.0/1307674368000.0) + y * // 1/15!
                          SLC_TYPE(1.0/355687428096000.0)))))))));  // 1/17!
        return log(sinh_x);
    } else if (x < SLC_TYPE(-0.5) * SLC_TYPE(SLC_LOG_EPSILON)) {
        return x + log(SLC_TYPE(0.5) * (SLC_TYPE(1.0) - exp(SLC_TYPE(-2.0) * x)));
    } else {
        return x - SLC_TYPE(M_LN2);
    }
}


/* -------------------------------------------------------------------------
 * slc_sf_lncosh -- GPU built-in version
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_lncosh_gpu(slc_type x) {
    return log(cosh(x));
}


/* -------------------------------------------------------------------------
 * slc_sf_lncosh -- GSL algorithm port (gsl_sf_trig.c : gsl_sf_lncosh_e)
 *
 * Three branches on |x|:
 *   |x| < 1       : slc_log1p(cosh_m1_series(x)) — 9-term Taylor for cosh(x)-1
 *   |x| < threshold: |x| + log(0.5*(1 + exp(-2|x|)))  threshold = -0.5*SLC_LOG_EPSILON
 *   |x| >= threshold: |x| - ln(2)  (exp(-2|x|) negligible)
 * Defined for all real x (cosh is even, always > 0).
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_lncosh_gsl(slc_type x) {
    slc_type ax = FABS(x);

    if (ax < SLC_TYPE(1.0)) {
        slc_type y = x * x;
        slc_type cosh_m1 = y * (SLC_TYPE(0.5) + y * (           // 1/2!
                            SLC_TYPE(1.0/24.0) + y * (           // 1/4!
                            SLC_TYPE(1.0/720.0) + y * (          // 1/6!
                            SLC_TYPE(1.0/40320.0) + y * (        // 1/8!
                            SLC_TYPE(1.0/3628800.0) + y * (      // 1/10!
                            SLC_TYPE(1.0/479001600.0) + y * (    // 1/12!
                            SLC_TYPE(1.0/87178291200.0) + y * (  // 1/14!
                            SLC_TYPE(1.0/20922789888000.0) + y * // 1/16!
                            SLC_TYPE(1.0/6402373705728000.0)))))))));  // 1/18!
        return slc_log1p(cosh_m1);
    } else if (ax < SLC_TYPE(-0.5) * SLC_TYPE(SLC_LOG_EPSILON)) {
        return ax + log(SLC_TYPE(0.5) * (SLC_TYPE(1.0) + exp(SLC_TYPE(-2.0) * ax)));
    } else {
        return ax - SLC_TYPE(M_LN2);
    }
}


/* -------------------------------------------------------------------------
 * slc_sf_angle_restrict_symm -- GPU built-in version
 * atan2(sin,cos) maps any angle to (-PI, PI] in one hardware instruction.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_angle_restrict_symm_gpu(slc_type theta) {
    return ATAN2(sin(theta), cos(theta));
}


/* -------------------------------------------------------------------------
 * slc_sf_angle_restrict_symm -- GSL algorithm port
 *   (gsl_sf_trig.c : gsl_sf_angle_restrict_symm_err_e)
 *
 * Extended-precision 2π reduction using 3-part Payne-Hanek P1/P2/P3:
 *   y = sign(theta) * 2 * floor(|theta| / TwoPi)
 *   r = ((theta - y*P1) - y*P2) - y*P3
 * One correction step if r drifts outside (-PI, PI] due to rounding.
 * Returns SLC_NAN when |theta| > 0.0625/SLC_EPSILON (precision fully lost).
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_angle_restrict_symm_gsl(slc_type theta) {
    slc_type P1    = SLC_TYPE(4.0 * 7.8539812564849853515625e-01);
    slc_type P2    = SLC_TYPE(4.0 * 3.7748947079307981766760e-08);
    slc_type P3    = SLC_TYPE(4.0 * 2.6951514290790594840552e-15);
    slc_type TwoPi = SLC_TYPE(2.0) * (P1 + P2 + P3);

    slc_type y = SLC_TYPE(SLC_SIGN(theta)) * SLC_TYPE(2.0) * floor(FABS(theta) / TwoPi);
    slc_type r = ((theta - y * P1) - y * P2) - y * P3;

    if      (r >  SLC_TYPE(M_PI)) r = ((r - SLC_TYPE(2.0)*P1) - SLC_TYPE(2.0)*P2) - SLC_TYPE(2.0)*P3;
    else if (r < -SLC_TYPE(M_PI)) r = ((r + SLC_TYPE(2.0)*P1) + SLC_TYPE(2.0)*P2) + SLC_TYPE(2.0)*P3;

    if (FABS(theta) > SLC_TYPE(0.0625) / SLC_TYPE(SLC_EPSILON))
        return SLC_TYPE(SLC_NAN);

    return r;
}


/* -------------------------------------------------------------------------
 * slc_sf_angle_restrict_pos -- GPU built-in version
 * GLSL mod(a,b) = a - b*floor(a/b) always returns [0, b) for b > 0.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_angle_restrict_pos_gpu(slc_type theta) {
    return FMOD(theta, SLC_TYPE(2.0) * SLC_TYPE(M_PI));
}


/* -------------------------------------------------------------------------
 * slc_sf_angle_restrict_pos -- GSL algorithm port
 *   (gsl_sf_trig.c : gsl_sf_angle_restrict_pos_err_e)
 *
 * Extended-precision 2π reduction using 3-part Payne-Hanek P1/P2/P3:
 *   y = 2 * floor(theta / TwoPi)   (no sign/fabs — target range [0, 2PI))
 *   r = ((theta - y*P1) - y*P2) - y*P3
 * One correction step if r drifts outside [0, TwoPi) due to rounding.
 * Returns SLC_NAN when |theta| > 0.0625/SLC_EPSILON (precision fully lost).
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_angle_restrict_pos_gsl(slc_type theta) {
    slc_type P1    = SLC_TYPE(4.0 * 7.85398125648498535156e-01);
    slc_type P2    = SLC_TYPE(4.0 * 3.77489470793079817668e-08);
    slc_type P3    = SLC_TYPE(4.0 * 2.69515142907905952645e-15);
    slc_type TwoPi = SLC_TYPE(2.0) * (P1 + P2 + P3);

    slc_type y = SLC_TYPE(2.0) * floor(theta / TwoPi);
    slc_type r = ((theta - y * P1) - y * P2) - y * P3;

    if      (r > TwoPi)           r = ((r - SLC_TYPE(2.0)*P1) - SLC_TYPE(2.0)*P2) - SLC_TYPE(2.0)*P3;
    else if (r < SLC_TYPE(0.0))   r = ((r + SLC_TYPE(2.0)*P1) + SLC_TYPE(2.0)*P2) + SLC_TYPE(2.0)*P3;

    if (FABS(theta) > SLC_TYPE(0.0625) / SLC_TYPE(SLC_EPSILON))
        return SLC_TYPE(SLC_NAN);

    return r;
}


/* =========================================================================
 * Implementation selectors
 * gpu=true or <FUNC>_USE_GPU_IMPL=true: use hardware built-in.
 * gpu=false and <FUNC>_USE_GPU_IMPL=false: use GSL algorithm port.
 * ========================================================================= */

DEVICE_FUNC slc_type slc_sf_sin(bool gpu, slc_type x) {
    if (SLC_SF_SIN_USE_GPU_IMPL || gpu) return slc_sf_sin_gpu(x);
    return slc_sf_sin_gsl(x);
}

DEVICE_FUNC slc_type slc_sf_cos(bool gpu, slc_type x) {
    if (SLC_SF_COS_USE_GPU_IMPL || gpu) return slc_sf_cos_gpu(x);
    return slc_sf_cos_gsl(x);
}

DEVICE_FUNC slc_type slc_sf_sinc(bool gpu, slc_type x) {
    if (SLC_SF_SINC_USE_GPU_IMPL || gpu) return slc_sf_sinc_gpu(x);
    return slc_sf_sinc_gsl(x);
}

DEVICE_FUNC slc_type slc_sf_lnsinh(bool gpu, slc_type x) {
    if (SLC_SF_LNSINH_USE_GPU_IMPL || gpu) return slc_sf_lnsinh_gpu(x);
    return slc_sf_lnsinh_gsl(x);
}

DEVICE_FUNC slc_type slc_sf_lncosh(bool gpu, slc_type x) {
    if (SLC_SF_LNCOSH_USE_GPU_IMPL || gpu) return slc_sf_lncosh_gpu(x);
    return slc_sf_lncosh_gsl(x);
}

DEVICE_FUNC slc_type slc_sf_angle_restrict_symm(bool gpu, slc_type theta) {
    if (SLC_SF_ANGLE_RESTRICT_SYMM_USE_GPU_IMPL || gpu) return slc_sf_angle_restrict_symm_gpu(theta);
    return slc_sf_angle_restrict_symm_gsl(theta);
}

DEVICE_FUNC slc_type slc_sf_angle_restrict_pos(bool gpu, slc_type theta) {
    if (SLC_SF_ANGLE_RESTRICT_POS_USE_GPU_IMPL || gpu) return slc_sf_angle_restrict_pos_gpu(theta);
    return slc_sf_angle_restrict_pos_gsl(theta);
}

#ifndef SLC_SF_HYPOT_USE_GPU_IMPL
#define SLC_SF_HYPOT_USE_GPU_IMPL false
#endif


#ifndef SLC_SF_POLAR_TO_RECT_USE_GPU_IMPL
#define SLC_SF_POLAR_TO_RECT_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_RECT_TO_POLAR_USE_GPU_IMPL
#define SLC_SF_RECT_TO_POLAR_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_COMPLEX_SIN_USE_GPU_IMPL
#define SLC_SF_COMPLEX_SIN_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_COMPLEX_COS_USE_GPU_IMPL
#define SLC_SF_COMPLEX_COS_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_COMPLEX_LOGSIN_USE_GPU_IMPL
#define SLC_SF_COMPLEX_LOGSIN_USE_GPU_IMPL false
#endif

DEVICE_FUNC slc_type slc_sf_hypot_gpu(slc_type x, slc_type y)
{
    return sqrt(x*x + y*y);
}

DEVICE_FUNC slc_result slc_sf_hypot_gsl(bool compute_err, slc_type x, slc_type y)
{
    if (x == SLC_TYPE(0.0) && y == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    slc_type a = FABS(x);
    slc_type b = FABS(y);
    slc_type mn = min(a, b);
    slc_type mx = max(a, b);
    slc_type rat       = mn / mx;
    slc_type root_term = sqrt(SLC_TYPE(1.0) + rat * rat);
    if (mx > SLC_TYPE(SLC_MAX) / root_term)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* overflow */
    slc_type val = mx * root_term;
    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_result slc_sf_hypot_r(bool compute_err, bool gpu, slc_type x, slc_type y)
{
    if (SLC_SF_HYPOT_USE_GPU_IMPL || gpu)
        return SLC_RESULT(slc_sf_hypot_gpu(x, y), SLC_TYPE(0.0));
    return slc_sf_hypot_gsl(compute_err, x, y);
}
DEVICE_FUNC slc_type slc_sf_hypot(bool gpu, slc_type x, slc_type y) { return slc_sf_hypot_r(false, gpu, x, y).x; }


DEVICE_FUNC slc_vec2_result slc_sf_polar_to_rect_gpu(slc_type r, slc_type theta)
{
    return slc_vec2_result(slc_vec2_type(r * cos(theta), r * sin(theta)),
                           slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
}

DEVICE_FUNC slc_vec2_result slc_sf_polar_to_rect_gsl(bool compute_err, slc_type r, slc_type theta)
{
    slc_type t = slc_sf_angle_restrict_symm(false, theta);
    slc_type c = cos(t);
    slc_type s = sin(t);
    slc_type xv = r * c;
    slc_type yv = r * s;
    slc_vec2_type val = slc_vec2_type(xv, yv);
    /* x error: angular rounding (∂cos/∂t = -sin) + rounding on result
     * y error: angular rounding (∂sin/∂t =  cos) + rounding on result */
    slc_vec2_type err = compute_err
                        ? slc_vec2_type(r * FABS(s * SLC_TYPE(SLC_EPSILON) * t) + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(xv),
                                        r * FABS(c * SLC_TYPE(SLC_EPSILON) * t) + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(yv))
                        : slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0));
    return slc_vec2_result(val, err);
}

DEVICE_FUNC slc_vec2_result slc_sf_polar_to_rect_r(bool compute_err, bool gpu, slc_type r, slc_type theta)
{
    if (SLC_SF_POLAR_TO_RECT_USE_GPU_IMPL || gpu) return slc_sf_polar_to_rect_gpu(r, theta);
    return slc_sf_polar_to_rect_gsl(compute_err, r, theta);
}
DEVICE_FUNC slc_vec2_type slc_sf_polar_to_rect(bool gpu, slc_type r, slc_type theta) { return slc_sf_polar_to_rect_r(false, gpu, r, theta).val; }

DEVICE_FUNC slc_vec2_result slc_sf_rect_to_polar_gpu(slc_type x, slc_type y)
{
    return slc_vec2_result(slc_vec2_type(sqrt(x*x + y*y), atan2(y, x)),
                           slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
}

DEVICE_FUNC slc_vec2_result slc_sf_rect_to_polar_gsl(bool compute_err, slc_type x, slc_type y)
{
    slc_result h = slc_sf_hypot_gsl(compute_err, x, y);
    if (h.x > SLC_TYPE(0.0)) {
        slc_type th    = atan2(y, x);
        slc_type th_err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(th) : SLC_TYPE(0.0);
        return slc_vec2_result(slc_vec2_type(h.x, th), slc_vec2_type(h.y, th_err));
    }
    return slc_vec2_result(slc_vec2_type(h.x, SLC_TYPE(SLC_NAN)), slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
}

DEVICE_FUNC slc_vec2_result slc_sf_rect_to_polar_r(bool compute_err, bool gpu, slc_type x, slc_type y)
{
    if (SLC_SF_RECT_TO_POLAR_USE_GPU_IMPL || gpu) return slc_sf_rect_to_polar_gpu(x, y);
    return slc_sf_rect_to_polar_gsl(compute_err, x, y);
}
DEVICE_FUNC slc_vec2_type slc_sf_rect_to_polar(bool gpu, slc_type x, slc_type y) { return slc_sf_rect_to_polar_r(false, gpu, x, y).val; }

DEVICE_FUNC slc_vec2_result slc_sf_complex_sin_gpu(slc_type zr, slc_type zi)
{
    return slc_vec2_result(slc_vec2_type(sin(zr) * cosh(zi), cos(zr) * sinh(zi)),
                           slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
}

DEVICE_FUNC slc_vec2_result slc_sf_complex_sin_gsl(bool compute_err, slc_type zr, slc_type zi)
{
    slc_type szr, szi;
    if (FABS(zi) < SLC_TYPE(1.0)) {
        slc_type y = zi * zi;
        slc_type sh = zi * (SLC_TYPE(1.0) + y * (
                     SLC_TYPE(1.0/6.0) + y * (
                     SLC_TYPE(1.0/120.0) + y * (
                     SLC_TYPE(1.0/5040.0) + y * (
                     SLC_TYPE(1.0/362880.0) + y * (
                     SLC_TYPE(1.0/39916800.0) + y * (
                     SLC_TYPE(1.0/6227020800.0) + y * (
                     SLC_TYPE(1.0/1307674368000.0) + y *
                     SLC_TYPE(1.0/355687428096000.0)))))))));
        slc_type ch_m1 = y * (SLC_TYPE(0.5) + y * (
                         SLC_TYPE(1.0/24.0) + y * (
                         SLC_TYPE(1.0/720.0) + y * (
                         SLC_TYPE(1.0/40320.0) + y * (
                         SLC_TYPE(1.0/3628800.0) + y * (
                         SLC_TYPE(1.0/479001600.0) + y * (
                         SLC_TYPE(1.0/87178291200.0) + y * (
                         SLC_TYPE(1.0/20922789888000.0) + y *
                         SLC_TYPE(1.0/6402373705728000.0)))))))));
        szr = sin(zr) * (ch_m1 + SLC_TYPE(1.0));
        szi = cos(zr) * sh;
    }
    else if (FABS(zi) < SLC_TYPE(SLC_LOG_MAX)) {
        slc_type ex = exp(zi);
        slc_type ch = SLC_TYPE(0.5) * (ex + SLC_TYPE(1.0) / ex);
        slc_type sh = SLC_TYPE(0.5) * (ex - SLC_TYPE(1.0) / ex);
        szr = sin(zr) * ch;
        szi = cos(zr) * sh;
    }
    else {
        return slc_vec2_result(slc_vec2_type(SLC_NAN, SLC_NAN),
                               slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
    }
    slc_vec2_type err = compute_err
                        ? slc_vec2_type(SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(szr),
                                        SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(szi))
                        : slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0));
    return slc_vec2_result(slc_vec2_type(szr, szi), err);
}

DEVICE_FUNC slc_vec2_result slc_sf_complex_sin_r(bool compute_err, bool gpu, slc_type zr, slc_type zi)
{
    if (SLC_SF_COMPLEX_SIN_USE_GPU_IMPL || gpu) return slc_sf_complex_sin_gpu(zr, zi);
    return slc_sf_complex_sin_gsl(compute_err, zr, zi);
}
DEVICE_FUNC slc_vec2_type slc_sf_complex_sin(bool gpu, slc_type zr, slc_type zi) { return slc_sf_complex_sin_r(false, gpu, zr, zi).val; }

DEVICE_FUNC slc_vec2_result slc_sf_complex_cos_gpu(slc_type zr, slc_type zi)
{
    return slc_vec2_result(slc_vec2_type(cos(zr) * cosh(zi), -sin(zr) * sinh(zi)),
                           slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
}

DEVICE_FUNC slc_vec2_result slc_sf_complex_cos_gsl(bool compute_err, slc_type zr, slc_type zi)
{
    slc_type czr, czi;
    if (FABS(zi) < SLC_TYPE(1.0)) {
        slc_type y = zi * zi;
        slc_type sh = zi * (SLC_TYPE(1.0) + y * (
                     SLC_TYPE(1.0/6.0) + y * (
                     SLC_TYPE(1.0/120.0) + y * (
                     SLC_TYPE(1.0/5040.0) + y * (
                     SLC_TYPE(1.0/362880.0) + y * (
                     SLC_TYPE(1.0/39916800.0) + y * (
                     SLC_TYPE(1.0/6227020800.0) + y * (
                     SLC_TYPE(1.0/1307674368000.0) + y *
                     SLC_TYPE(1.0/355687428096000.0)))))))));
        slc_type ch_m1 = y * (SLC_TYPE(0.5) + y * (
                         SLC_TYPE(1.0/24.0) + y * (
                         SLC_TYPE(1.0/720.0) + y * (
                         SLC_TYPE(1.0/40320.0) + y * (
                         SLC_TYPE(1.0/3628800.0) + y * (
                         SLC_TYPE(1.0/479001600.0) + y * (
                         SLC_TYPE(1.0/87178291200.0) + y * (
                         SLC_TYPE(1.0/20922789888000.0) + y *
                         SLC_TYPE(1.0/6402373705728000.0)))))))));
        czr =  cos(zr) * (ch_m1 + SLC_TYPE(1.0));
        czi = -sin(zr) * sh;
    }
    else if (FABS(zi) < SLC_TYPE(SLC_LOG_MAX)) {
        slc_type ex = exp(zi);
        slc_type ch = SLC_TYPE(0.5) * (ex + SLC_TYPE(1.0) / ex);
        slc_type sh = SLC_TYPE(0.5) * (ex - SLC_TYPE(1.0) / ex);
        czr =  cos(zr) * ch;
        czi = -sin(zr) * sh;
    }
    else {
        return slc_vec2_result(slc_vec2_type(SLC_NAN, SLC_NAN),
                               slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
    }
    slc_vec2_type err = compute_err
                        ? slc_vec2_type(SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(czr),
                                        SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(czi))
                        : slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0));
    return slc_vec2_result(slc_vec2_type(czr, czi), err);
}

DEVICE_FUNC slc_vec2_result slc_sf_complex_cos_r(bool compute_err, bool gpu, slc_type zr, slc_type zi)
{
    if (SLC_SF_COMPLEX_COS_USE_GPU_IMPL || gpu) return slc_sf_complex_cos_gpu(zr, zi);
    return slc_sf_complex_cos_gsl(compute_err, zr, zi);
}
DEVICE_FUNC slc_vec2_type slc_sf_complex_cos(bool gpu, slc_type zr, slc_type zi) { return slc_sf_complex_cos_r(false, gpu, zr, zi).val; }

DEVICE_FUNC slc_vec2_result slc_sf_complex_logsin_gpu(slc_type zr, slc_type zi)
{
    slc_vec2_result s   = slc_sf_complex_sin_gpu(zr, zi);
    slc_vec2_result ls  = slc_sf_complex_log_gpu(s.val.x, s.val.y);
    slc_type lszi = slc_sf_angle_restrict_symm(true, ls.val.y);
    return slc_vec2_result(slc_vec2_type(ls.val.x, lszi),
                           slc_vec2_type(SLC_TYPE(0.0), SLC_TYPE(0.0)));
}

DEVICE_FUNC slc_vec2_result slc_sf_complex_logsin_gsl(bool compute_err, slc_type zr, slc_type zi)
{
    slc_type lszr, lszi;
    slc_type lszr_err = SLC_TYPE(0.0), lszi_err = SLC_TYPE(0.0);
    if (zi > SLC_TYPE(60.0)) {
        lszr = -SLC_TYPE(M_LN2) + zi;
        lszi =  SLC_TYPE(0.5) * SLC_TYPE(M_PI) - zr;
        if (compute_err) {
            lszr_err = SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(lszr);
            lszi_err = SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(lszi);
        }
    }
    else if (zi < -SLC_TYPE(60.0)) {
        lszr = -SLC_TYPE(M_LN2) - zi;
        lszi = -SLC_TYPE(0.5) * SLC_TYPE(M_PI) + zr;
        if (compute_err) {
            lszr_err = SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(lszr);
            lszi_err = SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(lszi);
        }
    }
    else {
        slc_vec2_result s  = slc_sf_complex_sin_gsl(compute_err, zr, zi);
        slc_vec2_result ls = slc_sf_complex_log_gsl(compute_err, s.val.x, s.val.y);
        lszr = ls.val.x;  lszi = ls.val.y;
        lszr_err = ls.err.x; lszi_err = ls.err.y;
    }
    /* normalize imaginary part to (-π, π] — applied unconditionally, matches GSL */
    lszi = slc_sf_angle_restrict_symm(false, lszi);
    return slc_vec2_result(slc_vec2_type(lszr, lszi), slc_vec2_type(lszr_err, lszi_err));
}

DEVICE_FUNC slc_vec2_result slc_sf_complex_logsin_r(bool compute_err, bool gpu, slc_type zr, slc_type zi)
{
    if (SLC_SF_COMPLEX_LOGSIN_USE_GPU_IMPL || gpu) return slc_sf_complex_logsin_gpu(zr, zi);
    return slc_sf_complex_logsin_gsl(compute_err, zr, zi);
}
DEVICE_FUNC slc_vec2_type slc_sf_complex_logsin(bool gpu, slc_type zr, slc_type zi) { return slc_sf_complex_logsin_r(false, gpu, zr, zi).val; }

#endif
