#ifndef _SLC_SPECFUNC_BESSEL_INC_
#define _SLC_SPECFUNC_BESSEL_INC_

// Selector macros.

#ifndef SLC_SF_BESSEL_J0_USE_GPU_IMPL
#define SLC_SF_BESSEL_J0_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_J1_USE_GPU_IMPL
#define SLC_SF_BESSEL_J1_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_Y0_USE_GPU_IMPL
#define SLC_SF_BESSEL_Y0_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_Y1_USE_GPU_IMPL
#define SLC_SF_BESSEL_Y1_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_I0_USE_GPU_IMPL
#define SLC_SF_BESSEL_I0_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_I1_USE_GPU_IMPL
#define SLC_SF_BESSEL_I1_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_K0_USE_GPU_IMPL
#define SLC_SF_BESSEL_K0_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_K1_USE_GPU_IMPL
#define SLC_SF_BESSEL_K1_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_I0_SCALED_USE_GPU_IMPL
#define SLC_SF_BESSEL_I0_SCALED_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_I1_SCALED_USE_GPU_IMPL
#define SLC_SF_BESSEL_I1_SCALED_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_K0_SCALED_USE_GPU_IMPL
#define SLC_SF_BESSEL_K0_SCALED_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_K1_SCALED_USE_GPU_IMPL
#define SLC_SF_BESSEL_K1_SCALED_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_j0_USE_GPU_IMPL
#define SLC_SF_BESSEL_j0_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_j1_USE_GPU_IMPL
#define SLC_SF_BESSEL_j1_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_y0_USE_GPU_IMPL
#define SLC_SF_BESSEL_y0_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_BESSEL_y1_USE_GPU_IMPL
#define SLC_SF_BESSEL_y1_USE_GPU_IMPL false
#endif




// Helper and GPU/GSL functions

/* -------------------------------------------------------------------------
 * slc_cheb_eval_bj0 -- Chebyshev series for J0(x), |x| <= 4
 * order=12 (13 coefficients). Caller passes t = 0.125*y*y - 1, y = |x|.
 * Source: bessel_J0.c bj0_data, SLATEC besj0.
 * ------------------------------------------------------------------------- */

slc_type slc_cheb_eval_bj0(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0000000000000000074);  dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000000000000010619);  dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0000000000001265433);  dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000000000124235515);  dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0000000009838650793);  dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000000612108586630);  dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0000028916708643998);  dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000991127741995080);  dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0023114179304694015);  dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0332527231700357697);  dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.248983703498281314);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.665223007764405132);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.100254161968939137); /* j=0  */
}




/* -------------------------------------------------------------------------
 * slc_cheb_eval_bm0 -- Chebyshev series for J0/Y0 large-x amplitude correction
 * order=20 (21 coefficients). Caller passes z = 32/y² - 1, y = |x| > 4.
 * Shared by J0, J1, Y0, Y1. Source: bessel_amp_phase.c bm0_data.
 * ------------------------------------------------------------------------- */

slc_type slc_cheb_eval_bm0(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000004);   dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000012);   dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000034);   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000096);   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000275);   dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000814);   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000002511);   dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000008091);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000027408);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000098282);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000376226);   dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000001554107);   dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000007024759);   dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000035399669);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000204076188);   dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000001397113013);   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000012028628046);   dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000143300611424);   dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00002830579271257);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00142987707403484);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.09284961637381644); /* j=0  */
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_bth0 -- Chebyshev series for J0/Y0 large-x phase correction
 * order=23 (24 coefficients). Caller passes z = 32/y² - 1, y = |x| > 4.
 * Shared by J0, Y0. Source: bessel_amp_phase.c bth0_data.
 * ------------------------------------------------------------------------- */

slc_type slc_cheb_eval_bth0(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000000036);  dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000000087);  dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000000210);  dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000000522);  dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000001325);  dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000003448);  dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000009229);  dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000025465);  dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000072659);  dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000215126);  dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000663693);  dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000002144188);  dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000007297935);  dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000026363898);  dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000102035840);  dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000428198396);  dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000001979526776);  dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000010300442889);  dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000062197400101);  dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000456093019869);  dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000004368050165742);  dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000062183633402968);  dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.001737098307508963);  dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.24639163774300119); /* j=0  */
}


/* -------------------------------------------------------------------------
 * slc_sf_bessel_cos_pi4 -- cos(y - π/4 + eps) used in large-x Bessel evaluation
 *
 * Expands as (ceps*(sin(y)+cos(y)) - seps*(sin(y)-cos(y))) / √2.
 * Two branches on eps:
 *   |eps| < ROOT5_EPSILON : Taylor  seps ≈ eps·(1 − eps²/6·(1 − eps²/20))
 *                                   ceps ≈ 1 − eps²/2·(1 − eps²/12)
 *   otherwise             : sin(eps), cos(eps) directly
 * Shared by J0, J1, Y0, Y1. Source: bessel.c:778.
 * ------------------------------------------------------------------------- */

slc_type slc_sf_bessel_cos_pi4(slc_type y, slc_type eps) {
    slc_type sy   = sin(y);
    slc_type cy   = cos(y);
    slc_type s    = sy + cy;
    slc_type d    = sy - cy;
    slc_type seps, ceps;
    if (FABS(eps) < SLC_TYPE(SLC_ROOT5_EPSILON)) {
        slc_type e2 = eps * eps;
        seps = eps * (SLC_TYPE(1.0) - e2 / SLC_TYPE(6.0)  * (SLC_TYPE(1.0) - e2 / SLC_TYPE(20.0)));
        ceps = SLC_TYPE(1.0)        - e2 / SLC_TYPE(2.0)  * (SLC_TYPE(1.0) - e2 / SLC_TYPE(12.0));
    } else {
        seps = sin(eps);
        ceps = cos(eps);
    }
    return (ceps * s - seps * d) / SLC_TYPE(M_SQRT2);
}


// Main selector functions

slc_type slc_sf_bessel_J0        (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_J1        (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_Y0        (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_Y1        (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_I0        (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_I1        (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_K0        (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_K1        (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_I0_scaled (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_I1_scaled (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_K0_scaled (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_K1_scaled (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_j0        (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_j1        (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_y0        (bool gpu, slc_type x) {}

slc_type slc_sf_bessel_y1        (bool gpu, slc_type x) {}

#endif
