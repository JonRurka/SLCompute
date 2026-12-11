#ifndef _SLC_SPECFUNC_ERF_INC_
#define _SLC_SPECFUNC_ERF_INC_

// Selector macros.

#ifndef SLC_SF_ERFC_USE_GPU_IMPL
#define SLC_SF_ERFC_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_ERF_USE_GPU_IMPL
#define SLC_SF_ERF_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_ERF_Z_USE_GPU_IMPL
#define SLC_SF_ERF_Z_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_ERF_Q_USE_GPU_IMPL
#define SLC_SF_ERF_Q_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_HAZARD_USE_GPU_IMPL
#define SLC_SF_HAZARD_USE_GPU_IMPL false
#endif








// Helper and GPU/GSL functions

/* -------------------------------------------------------------------------
 * slc_sf_erfc8_sum -- rational P(x)/Q(x) approximation for erfc(x), x > 8
 * Hart et al, Computer Approximations, index 5725.
 * P: degree 5 (6 coefficients), Q: degree 6 (7 coefficients).
 * Returns the sum factor; caller multiplies by exp(-x^2) to get erfc(x).
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_erfc8_sum(slc_type x) {
    slc_type num = SLC_TYPE(2.97886562639399288862) + x * (
                   SLC_TYPE(7.409740605964741794425) + x * (
                   SLC_TYPE(6.1602098531096305440906) + x * (
                   SLC_TYPE(5.019049726784267463450058) + x * (
                   SLC_TYPE(1.275366644729965952479585264) + x *
                   SLC_TYPE(0.5641895835477550741253201704)))));

    slc_type den = SLC_TYPE(3.3690752069827527677) + x * (
                   SLC_TYPE(9.608965327192787870698) + x * (
                   SLC_TYPE(17.08144074746600431571095) + x * (
                   SLC_TYPE(12.0489519278551290360340491) + x * (
                   SLC_TYPE(9.396034016235054150430579648) + x * (
                   SLC_TYPE(2.260528520767326969591866945) + x *
                   SLC_TYPE(1.0))))));

    return num / den;
}


DEVICE_FUNC slc_type slc_sf_erfc8(slc_type x) {
    return slc_sf_erfc8_sum(x) * exp(-x * x);
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_erfc_xlt1 -- Chebyshev series for erfc((t+1)/2), -1 < t < 1
 * order=19 (20 coefficients). Caller passes t = 2*|x| - 1 for |x| in [0,1].
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_erfc_xlt1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.29599561220523396007359328540e-19); dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.45935306460536488037576200030e-18); dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.44506492869699938239521607493e-16); dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.85627169231704599442806370690e-16); dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.95144010922293091898995913038e-14); dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.36250074650698280575807934155e-13); dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.22990255539358204580285098119e-12); dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.14273991996785367924201401812e-11); dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.06343904872070629406401492476e-10); dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.72571296330561699984539141865e-9);  dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.41158092748813114560316684249e-8);  dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.78184788833537885382530989578e-7);  dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.23337485234257134673693179020e-7);  dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00002211114704099526291538556);     dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00001836389292149396270416979);     dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00129194104658496953494224761);     dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00449293488768382749558001242);     dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.04955262679620434040357683080);     dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.42582445804381043569204735291);     dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(1.06073416421769980345174155056); /* j=0 */
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_erfc_x15 -- Chebyshev series for erfc(x)*exp(x^2), 1 < x < 5
 * order=24 (25 coefficients). Caller passes t = 0.5*(x - 3) for x in [1,5].
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_erfc_x15(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.50826648032737849245113757340e-16); dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.90685978789192181051961024995e-15); dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 9.89705409478327321641264227110e-15); dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.06258237507038698392265499770e-14); dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.55385883033257575402681845385e-13); dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.26994639225668496876152836555e-12); dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.22171792645348091472914001250e-12); dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.00141127395323902092018744545e-11); dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.42483346273207784489792999706e-10); dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.65174789720310713757307724790e-10); dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.05157051905475145520096717210e-9);  dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.37460865539865444777251011793e-8);  dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.07462122724551777372119408710e-8);  dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.63098662650834130067808832725e-7);  dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.11558657244432857487884006422e-6);  dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.62530981164919445131297264430e-6);  dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000018725312521489179015872934);    dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000073906170662206760483959432);    dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000283859419210073742736310108);    dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.001058699227195126547306482530);    dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.003824682739750469767692372556);    dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.013343124200271211203618353102);    dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.044786499817939267247056666937);    dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.143958836762168335790826895326);    dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.44045832024338111077637466616); /* j=0 */
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_erfc_x510 -- Chebyshev series for erfc(x)*x*exp(x^2), 5 < x < 10
 * order=19 (20 coefficients). Caller passes t = (2*x - 15)/5 for x in [5,10].
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_erfc_x510(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 9.12600607264794717315507477670e-17); dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.07970619384160374392535453420e-16); dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.92607828989125810013581287560e-15); dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.51045971047162509999527428316e-14); dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.58953143706980770269506726000e-13); dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.96019290955316888445830597430e-13); dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.17253683874528285729910462130e-12); dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.78022521563251805044056974560e-11); dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.28570483090160869607683087722e-10); dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.36291114862793031395712122089e-9);  dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.00253111512943601598732144340e-9);  dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.61833026634844152345304095560e-8);  dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.61311930343463958393485241947e-7);  dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.44464794206689070402099225301e-6);  dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.76515264697061049477127605790e-6);  dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000040276384918650072591781859);    dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000199094325044940833965078819);    dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000916623948045470238763619870);    dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.003736240359381998520654927536);    dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(1.11684990123545698684297865808); /* j=0 */
}









/* -------------------------------------------------------------------------
 * slc_sf_erfc_gsl -- GSL algorithm port (gsl_sf_erf.c : gsl_sf_erfc_e)
 *
 * Four-region Chebyshev/rational approximation:
 *   |x| <= 1  : Chebyshev on erfc((t+1)/2),          t = 2|x| - 1
 *   |x| <= 5  : exp(-x^2) * Chebyshev on erfc*exp,   t = 0.5*(|x| - 3)
 *   |x| < 10  : exp(-x^2)/|x| * Chebyshev on erfc*x*exp, t = (2|x|-15)/5
 *   |x| >= 10 : rational P/Q via erfc8 * exp(-x^2)
 *   x < 0     : erfc(-x) = 2 - erfc(x)
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_erfc_gsl(slc_type x) {
    slc_type ax = FABS(x);
    slc_type e_val;

    if (ax <= SLC_TYPE(1.0)) {
        slc_type t = SLC_TYPE(2.0) * ax - SLC_TYPE(1.0);
        e_val = slc_cheb_eval_erfc_xlt1(t);
    } else if (ax <= SLC_TYPE(5.0)) {
        slc_type ex2 = exp(-x * x);
        slc_type t = SLC_TYPE(0.5) * (ax - SLC_TYPE(3.0));
        e_val = ex2 * slc_cheb_eval_erfc_x15(t);
    } else if (ax < SLC_TYPE(10.0)) {
        slc_type exterm = exp(-x * x) / ax;
        slc_type t = (SLC_TYPE(2.0) * ax - SLC_TYPE(15.0)) / SLC_TYPE(5.0);
        e_val = exterm * slc_cheb_eval_erfc_x510(t);
    } else {
        e_val = slc_sf_erfc8(ax);
    }

    if (x < SLC_TYPE(0.0)) return SLC_TYPE(2.0) - e_val;
    return e_val;
}

/* -------------------------------------------------------------------------
 * slc_sf_erfc_gpu -- OpenCL has native erfc(); Vulkan/GLSL has no built-in.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_erfc_gpu(slc_type x) {
#if USL_OPENCL
    return erfc(x);
#else
    return slc_sf_erfc_gsl(x);
#endif
}


/* -------------------------------------------------------------------------
 * slc_sf_erf_gsl -- GSL algorithm port (gsl_sf_erf.c : gsl_sf_erf_e)
 *
 * Two-region algorithm:
 *   |x| < 1  : Taylor series  erf(x) = (2/√π) x·Σ(−1)^n x^{2n}/(n!(2n+1))
 *              11 terms give full float32 accuracy on [−1, 1]
 *   |x| >= 1 : 1 − erfc(x); no catastrophic cancellation here
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_erf_gsl(slc_type x) {
    if (FABS(x) < SLC_TYPE(1.0)) {
        slc_type x2 = x * x;
        return SLC_TYPE(M_2_SQRTPI) * x * (SLC_TYPE(1.0) + x2 * (
               SLC_TYPE(-1.0/3.0) + x2 * (
               SLC_TYPE(1.0/10.0) + x2 * (
               SLC_TYPE(-1.0/42.0) + x2 * (
               SLC_TYPE(1.0/216.0) + x2 * (
               SLC_TYPE(-1.0/1320.0) + x2 * (
               SLC_TYPE(1.0/9360.0) + x2 * (
               SLC_TYPE(-1.0/75600.0) + x2 * (
               SLC_TYPE(1.0/685440.0) + x2 * (
               SLC_TYPE(-1.0/6894720.0) + x2 *
               SLC_TYPE(1.0/76204800.0)))))))))));
    }
    return SLC_TYPE(1.0) - slc_sf_erfc(false, x);
}

/* -------------------------------------------------------------------------
 * slc_sf_erf_gpu -- OpenCL has native erf(); Vulkan/GLSL has no built-in.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_erf_gpu(slc_type x) {
#if USL_OPENCL
    return erf(x);
#else
    return slc_sf_erf_gsl(x);
#endif
}

/* -------------------------------------------------------------------------
 * slc_sf_erf_Q_gsl -- GSL algorithm port (gsl_sf_erf.c : gsl_sf_erf_Q_e)
 *
 * Q(x) = P(X > x) = (1/2) erfc(x/√2), the standard normal upper tail.
 * GPU path uses OpenCL erfc() built-in when available.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_erf_Q_gsl(slc_type x) {
    return SLC_TYPE(0.5) * slc_sf_erfc_gsl(x * SLC_TYPE(M_SQRT1_2));
}

DEVICE_FUNC slc_type slc_sf_erf_Q_gpu(slc_type x) {
#if USL_OPENCL
    return SLC_TYPE(0.5) * erfc(x * SLC_TYPE(M_SQRT1_2));
#else
    return slc_sf_erf_Q_gsl(x);
#endif
}


// Main selector functions

DEVICE_FUNC slc_type slc_sf_erfc(bool gpu, slc_type x) {
    if (SLC_SF_ERFC_USE_GPU_IMPL || gpu) return slc_sf_erfc_gpu(x);
    return slc_sf_erfc_gsl(x);
}

/* -------------------------------------------------------------------------
 * slc_sf_log_erfc_gsl -- GSL algorithm port (gsl_sf_erf.c : gsl_sf_log_erfc_e)
 *
 * Three-region algorithm for log(erfc(x)):
 *   |x| small : Taylor series in y = x/sqrt(pi); avoids cancellation in
 *               log(erfc) near x=0 where erfc approaches 1.
 *               Threshold: x^2 < 10 * ROOT6_EPSILON (matches GSL).
 *   x > 8     : log(erfc8_sum(x)) - x^2  (log-space rational, avoids underflow)
 *   otherwise : log(erfc(x)) directly
 * No GPU native built-in exists for log(erfc); algorithm is the same on all platforms.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_log_erfc(bool gpu, slc_type x) {
    if (x * x < SLC_TYPE(10.0) * SLC_TYPE(SLC_ROOT6_EPSILON)) {
        slc_type y = x / SLC_TYPE(M_SQRTPI);
        slc_type s = SLC_TYPE( 0.00125993961762116) + y * (
                     SLC_TYPE( 0.00556964649138)    + y * (
                     SLC_TYPE(-0.0045563339802)     + y * (
                     SLC_TYPE( 0.0009461589032)     + y * (
                     SLC_TYPE( 0.0013200243174)     + y * (
                     SLC_TYPE(-0.00142906)          + y *
                     SLC_TYPE( 0.00048204))))));
        s = y * (SLC_TYPE(1.0)                          + y * (
                 SLC_TYPE(1.0)                          + y * (
                 SLC_TYPE((4.0 - M_PI) / 3.0)           + y * (
                 SLC_TYPE(2.0 * (1.0 - M_PI / 3.0))     + y * (
                 SLC_TYPE(-0.001829764677455021)         + y * (
                 SLC_TYPE( 0.02629651521057465)          + y * (
                 SLC_TYPE(-0.01621575378835404)          + y * s)))))));
        return SLC_TYPE(-2.0) * s;
    }
    if (x > SLC_TYPE(8.0)) {
        return log(slc_sf_erfc8_sum(x)) - x * x;
    }
    return log(slc_sf_erfc(gpu, x));
}

DEVICE_FUNC slc_type slc_sf_erf(bool gpu, slc_type x) {
    if (SLC_SF_ERF_USE_GPU_IMPL || gpu) return slc_sf_erf_gpu(x);
    return slc_sf_erf_gsl(x);
}

/* -------------------------------------------------------------------------
 * slc_sf_erf_Z_gsl -- GSL algorithm port (gsl_sf_erf.c : gsl_sf_erf_Z_e)
 *
 * Z(x) = exp(−x²/2) / sqrt(2π), the standard normal PDF.
 * No GPU native built-in; algorithm is the same on all platforms.
 * sqrt(2π) = M_SQRT2 * M_SQRTPI
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_erf_Z(slc_type x) {
    return exp(SLC_TYPE(-0.5) * x * x) / (SLC_TYPE(M_SQRT2) * SLC_TYPE(M_SQRTPI));
}

DEVICE_FUNC slc_type slc_sf_erf_Q(bool gpu, slc_type x) {
    if (SLC_SF_ERF_Q_USE_GPU_IMPL || gpu) return slc_sf_erf_Q_gpu(x);
    return slc_sf_erf_Q_gsl(x);
}

/* -------------------------------------------------------------------------
 * slc_sf_hazard_gsl -- GSL algorithm port (gsl_sf_erf.c : gsl_sf_hazard_e)
 *
 * H(x) = Z(x)/Q(x), the hazard rate of the standard normal.
 * Two regions to avoid float32 underflow in Z(x) for large x:
 *   x < 12   : direct Z(x)/Q(x); exp(−x²/2) is representable in float32
 *   x >= 12  : asymptotic inverse Mills ratio expansion
 *              1/H ≈ (1/x)(1 − 1/x² + 3/x⁴ − 15/x⁶ + 105/x⁸)
 * No GPU native built-in; algorithm is the same on all platforms.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_hazard(bool gpu, slc_type x) {
    if (x < SLC_TYPE(12.0)) {
        return slc_sf_erf_Z(x) / slc_sf_erf_Q(gpu, x);
    }
    slc_type w = SLC_TYPE(1.0) / (x * x);
    return x / (SLC_TYPE(1.0) + w * (SLC_TYPE(-1.0) + w * (SLC_TYPE(3.0) + w * (SLC_TYPE(-15.0) + w * SLC_TYPE(105.0)))));
}

#endif
