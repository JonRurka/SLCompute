#ifndef _SLC_SPECFUNC_BESSEL_INC_
#define _SLC_SPECFUNC_BESSEL_INC_

#include "bessel_olver.inc"
#include "bessel_debye.inc"


/* =========================================================================
 * Helper forward declarations
 * ========================================================================= */

/* J0 / Y0 helpers */
DEVICE_FUNC slc_type slc_cheb_eval_bj0  (slc_type x);               /* J0 small-x,         t = 0.125*y²-1          */
DEVICE_FUNC slc_type slc_cheb_eval_by0  (slc_type x);               /* Y0 small-x,         t = 0.125*x²-1          */
DEVICE_FUNC slc_type slc_cheb_eval_bm0  (slc_type x);               /* J0/Y0 large-x ampl, t = 32/y²-1             */
DEVICE_FUNC slc_type slc_cheb_eval_bth0 (slc_type x);               /* J0/Y0 large-x phase,t = 32/y²-1             */

/* J1 / Y1 helpers */
DEVICE_FUNC slc_type slc_cheb_eval_bj1  (slc_type x);               /* J1 small-x,         t = 0.125*y²-1          */
DEVICE_FUNC slc_type slc_cheb_eval_by1  (slc_type x);               /* Y1 small-x,         t = 0.125*x²-1          */
DEVICE_FUNC slc_type slc_cheb_eval_bm1  (slc_type x);               /* J1/Y1 large-x ampl, t = 32/y²-1             */
DEVICE_FUNC slc_type slc_cheb_eval_bth1 (slc_type x);               /* J1/Y1 large-x phase,t = 32/y²-1             */

/* Shared trig helpers */
DEVICE_FUNC slc_type slc_sf_bessel_cos_pi4 (slc_type y, slc_type eps); /* cos(y - π/4 + eps) */
DEVICE_FUNC slc_type slc_sf_bessel_sin_pi4 (slc_type y, slc_type eps); /* sin(y - π/4 + eps) */

/* I0 / I0_scaled helpers */
DEVICE_FUNC slc_type slc_cheb_eval_bi0  (slc_type x);               /* I0 y<=3,            t = y²/4.5-1            */
DEVICE_FUNC slc_type slc_cheb_eval_ai0  (slc_type x);               /* I0_scaled 3<y<=8,   t = (48/y-11)/5         */
DEVICE_FUNC slc_type slc_cheb_eval_ai02 (slc_type x);               /* I0_scaled y>8,      t = 16/y-1              */

/* I1 / I1_scaled helpers */
DEVICE_FUNC slc_type slc_cheb_eval_bi1  (slc_type x);               /* I1 y<=3,            t = y²/4.5-1            */
DEVICE_FUNC slc_type slc_cheb_eval_ai1  (slc_type x);               /* I1_scaled 3<y<=8,   t = (48/y-11)/5         */
DEVICE_FUNC slc_type slc_cheb_eval_ai12 (slc_type x);               /* I1_scaled y>8,      t = 16/y-1              */

/* K0 / K0_scaled helpers */
DEVICE_FUNC slc_type slc_horner_k0_poly  (slc_type x);              /* K0 small-x num,     t = x²                  */
DEVICE_FUNC slc_type slc_horner_i0k_poly (slc_type x);              /* K0 small-x log term,t = x²/4                */
DEVICE_FUNC slc_type slc_cheb_eval_ak0   (slc_type x);              /* K0_scaled 1<=x<=8,  t = (16/x-9)/7          */
DEVICE_FUNC slc_type slc_cheb_eval_ak02  (slc_type x);              /* K0_scaled x>8,      t = 16/x-1              */

/* K1 / K1_scaled helpers */
DEVICE_FUNC slc_type slc_horner_k1_poly  (slc_type x);              /* K1 small-x num,     t = x²                  */
DEVICE_FUNC slc_type slc_horner_i1k_poly (slc_type x);              /* K1 small-x i1 term, t = x²/4                */
DEVICE_FUNC slc_type slc_cheb_eval_ak1   (slc_type x);              /* K1_scaled 1<=x<=8,  t = (16/x-9)/7          */
DEVICE_FUNC slc_type slc_cheb_eval_ak12  (slc_type x);              /* K1_scaled x>8,      t = 16/x-1              */

/* Recurrence / CF helpers (integer-order functions — section 3c) */
DEVICE_FUNC slc_result slc_bessel_IJ_taylor             (slc_type nu, slc_type x, int sign, int kmax); /* Taylor series for Jν or Iν at small x; sign=-1→J, +1→I */
DEVICE_FUNC slc_result slc_bessel_J_CF1                 (slc_type nu, slc_type x);                     /* CF1 for Jν: .x=J_{nu+1}/J_nu ratio, .y=sign */
DEVICE_FUNC slc_type   slc_bessel_I_CF1_ser             (slc_type nu, slc_type x);                     /* CF1 series for Iν: I_{nu+1}/I_nu ratio */
DEVICE_FUNC slc_type   slc_bessel_il_CF1                (int l, slc_type x);                           /* CF1 for spherical iₗ backward recurrence */

/* Large-x and Olver uniform asymptotic helpers (fractional-order ν) */
DEVICE_FUNC slc_result slc_bessel_Jnu_asympx            (slc_type nu, slc_type x); /* large-x: Jν ≈ √(2/πx)·cos(x − νπ/2 − π/4) */
DEVICE_FUNC slc_result slc_bessel_Jnu_asymp_Olver       (slc_type nu, slc_type x); /* Olver uniform asymptotic for Jν */
DEVICE_FUNC slc_result slc_bessel_Ynu_asympx            (slc_type nu, slc_type x); /* large-x asymptotic for Yν */
DEVICE_FUNC slc_result slc_bessel_Ynu_asymp_Olver       (slc_type nu, slc_type x); /* Olver uniform asymptotic for Yν */
DEVICE_FUNC slc_result slc_bessel_Inu_scaled_asymp_unif (slc_type nu, slc_type x); /* uniform asymptotic for scaled Iν */
DEVICE_FUNC slc_result slc_bessel_Knu_scaled_asympx     (slc_type nu, slc_type x); /* large-x asymptotic for scaled Kν */
DEVICE_FUNC slc_result slc_bessel_Knu_scaled_asymp_unif (slc_type nu, slc_type x); /* Olver uniform asymptotic for scaled Kν */

/* Small-x series helpers */
DEVICE_FUNC slc_result slc_bessel_Yn_small_x            (int n, slc_type x); /* small-x series for Yₙ; uses psi_int, fact, log */
DEVICE_FUNC slc_result slc_bessel_Kn_scaled_small_x     (int n, slc_type x); /* small-x scaled series for Kₙ; uses psi_int, fact, log */
DEVICE_FUNC slc_result slc_bessel_yl_small_x            (int l, slc_type x); /* small-x series for yₗ; uses lngamma, fact, log */
DEVICE_FUNC slc_result slc_bessel_kl_scaled_small_x     (int l, slc_type x); /* small-x for scaled kₗ; calls il_scaled */

/* Spherical modified Bessel base cases: lowercase i/k = spherical (not in §3a) */
DEVICE_FUNC slc_result slc_bessel_i0_scaled             (slc_type x); /* e^(-|x|)·i₀(x) = (1-e^(-2|x|))/(2|x|) */
DEVICE_FUNC slc_result slc_bessel_i1_scaled             (slc_type x); /* e^(-|x|)·i₁(x) */
DEVICE_FUNC slc_result slc_bessel_i2_scaled             (slc_type x); /* e^(-|x|)·i₂(x) */
DEVICE_FUNC slc_result slc_bessel_k0_scaled             (slc_type x); /* e^x·k₀(x) = 1/x */
DEVICE_FUNC slc_result slc_bessel_k1_scaled             (slc_type x); /* e^x·k₁(x) = 1/x + 1/x² */
DEVICE_FUNC slc_result slc_bessel_k2_scaled             (slc_type x); /* e^x·k₂(x) = 1/x + 3/x² + 3/x³ */

/* Olver ζ-function inverse: given -ζ returns z where the Olver mapping holds */
DEVICE_FUNC slc_type   slc_bessel_Olver_zofmzeta        (slc_type minus_zeta);


// Helper and GPU/GSL functions

/* -------------------------------------------------------------------------
 * slc_cheb_eval_bj0 -- Chebyshev series for J0(x), |x| <= 4
 * order=12 (13 coefficients). Caller passes t = 0.125*y*y - 1, y = |x|.
 * Source: bessel_J0.c bj0_data, SLATEC besj0.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_bj0(slc_type x) {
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
 * slc_cheb_eval_bj1 -- Chebyshev series for J1(x), |x| <= 4
 * order=11 (12 coefficients). Caller passes t = 0.125*y*y - 1, y = |x|.
 * Source: bessel_J1.c bj1_data, SLATEC besj1.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_bj1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000000044);  dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000005840);  dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000632761);  dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000055911823);  dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000003936093079);  dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000214293917143);  dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000008678948686278);  dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000247996229415914);  dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.004631514809625081);  dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.050127080984469569);  dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.25361521830790640);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.11726141513332787); /* j=0  */
}




/* -------------------------------------------------------------------------
 * slc_cheb_eval_by0 -- Chebyshev series for Y0(x), 0 < x <= 4
 * order=12 (13 coefficients). Caller passes t = 0.125*x*x - 1.
 * Source: bessel_Y0.c by0_data, SLATEC besy0.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_by0(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000000011);  dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000001641);  dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000188105);  dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000017648232);  dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000001324976772);  dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000077293842676);  dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000003369747162423);  dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000103975453939057);  dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.002090391647700486);  dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.023662749183969695);  dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.104378847997942490);  dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.128345237560420350);  dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.011277839392865573); /* j=0  */
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_by1 -- Chebyshev series for Y1(x), 0 < x <= 4
 * order=13 (14 coefficients). Caller passes t = 0.125*x*x - 1.
 * Source: bessel_Y1.c by1_data, SLATEC besy1.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_by1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000000186);  dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000027838);  dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000003487488);  dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000360987815);  dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000030230656018);  dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000001994539657390);  dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000100137438166600);  dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00003647361487958306);  dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00089790591196483523);  dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.01325088122175709545);  dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.08936164528860504117);  dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00649996189992317500);  dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.262707897433500450);    dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.03208047100611908629); /* j=0  */
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_bm0 -- Chebyshev series for J0/Y0 large-x amplitude correction
 * order=20 (21 coefficients). Caller passes z = 32/y² - 1, y = |x| > 4.
 * Shared by J0, J1, Y0, Y1. Source: bessel_amp_phase.c bm0_data.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_bm0(slc_type x) {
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
 * slc_cheb_eval_bm1 -- Chebyshev series for J1/Y1 large-x amplitude correction
 * order=20 (21 coefficients). Caller passes z = 32/y² - 1, y = |x| > 4.
 * Shared by J1, Y1. Source: bessel_amp_phase.c bm1_data.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_bm1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000005);   dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000014);   dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000039);   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000109);   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000315);   dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000939);   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000002913);   dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000009450);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000032265);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000116765);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000451884);   dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000001891492);   dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000008691795);   dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000044740209);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000265416023);   dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000001893209930);   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000017377182007);   dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000231349417339);   dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00005661639504035);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00442443893702345);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.1047362510931285); /* j=0  */
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_bth0 -- Chebyshev series for J0/Y0 large-x phase correction
 * order=23 (24 coefficients). Caller passes z = 32/y² - 1, y = |x| > 4.
 * Shared by J0, Y0. Source: bessel_amp_phase.c bth0_data.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_bth0(slc_type x) {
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
 * slc_cheb_eval_bth1 -- Chebyshev series for J1/Y1 large-x phase correction
 * order=23 (24 coefficients). Caller passes z = 32/y² - 1, y = |x| > 4.
 * Shared by J1, Y1. Source: bessel_amp_phase.c bth1_data.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_bth1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000000040);  dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000000097);  dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000000237);  dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000000589);  dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000001500);  dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000003919);  dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000010534);  dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000029205);  dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000083773);  dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000249527);  dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000000775085);  dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000002523758);  dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000008668640);  dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000031656485);  dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000000124135944);  dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000529495100);  dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000002499565654);  dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000013376886564);  dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000000084066228945);  dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000655495621447);  dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000006964561891648);  dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000119818510964326);  dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.004571755659637690);  dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.74060141026313850); /* j=0  */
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

DEVICE_FUNC slc_type slc_sf_bessel_cos_pi4(slc_type y, slc_type eps) {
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


/* -------------------------------------------------------------------------
 * slc_sf_bessel_sin_pi4 -- sin(y - π/4 + eps) used in large-x Bessel evaluation
 *
 * Identical structure to slc_sf_bessel_cos_pi4; only the final combination
 * differs: (ceps·d + seps·s) / √2  where d = sin(y) - cos(y).
 * Shared by J1, Y0, Y1. Source: bessel.c:816.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_sf_bessel_sin_pi4(slc_type y, slc_type eps) {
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
    return (ceps * d + seps * s) / SLC_TYPE(M_SQRT2);
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_bi0 -- Chebyshev series for I0_scaled(x), y <= 3
 * order=11 (12 coefficients). Caller passes t = y*y/4.5 - 1, y = |x|.
 * Source: bessel_I0.c bi0_data, SLATEC besi0.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_bi0(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000000245);  dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000053339);  dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000009579451);  dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000001396650044);  dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000161384906966);  dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000014340062895106);  dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000942265768600193);  dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00043442709008164874);  dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.01304891466707290428);  dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.22826445869203013390);  dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.92733795399380827000);  dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.07660547252839144951); /* j=0  */
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_ai0 -- Chebyshev series for I0_scaled(x), 3 < y <= 8
 * order=20 (21 coefficients). Caller passes t = (48/y - 11)/5, y = |x|.
 * Source: bessel_I0.c ai0_data, SLATEC besi0.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_ai0(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000007);   dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000071);   dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000314);   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000608);   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000002415);   dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000027155);   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000114684);   dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000112822);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000001757854);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000011916228);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000022925563);   dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000155964859);   dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000001204463945);   dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000825247260);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000027838499429);   dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000078261435014);   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000790117997921);   dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00001070076463439);   dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00041531313389237);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00759138081082334);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.07575994494023796); /* j=0  */
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_ai02 -- Chebyshev series for I0_scaled(x), y > 8
 * order=21 (22 coefficients). Caller passes t = 16/y - 1, y = |x|.
 * Source: bessel_I0.c ai02_data, SLATEC besi0.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_ai02(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000003);   dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000027);   dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000034);   dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000176);   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000000382);   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000954);   dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000004151);   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000001539);   dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000038529);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000000071801);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000179419);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000001321580);   dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000003149915);   dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000001188914);   dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000049406022);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000339623203);   dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000002266668991);   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000020489185893);   dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000289137052082);   dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00006889758346918);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00336911647825569);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.05449041101410882); /* j=0  */
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_bi1 -- Chebyshev series for I1(y)/y - 0.875, y <= 3
 * order=10 (11 coefficients). Caller passes t = y*y/4.5 - 1, y = |x|.
 * Source: bessel_I1.c bi1_data, SLATEC besi1.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_bi1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000000024);   dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000004741);   dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000000766380);   dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000000099322077);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000010042493924);   dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000000764902676483);   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000041888521098377);   dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.001545394556300123);   dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.034838994299959456);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.407348876675464810);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.001971713261099859); /* j=0  */
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_ai1 -- Chebyshev series for I1_scaled(y) - 0.375, 3 < y <= 8
 * order=20 (21 coefficients). Caller passes t = (48/y - 11)/5, y = |x|.
 * Source: bessel_I1.c ai1_data, SLATEC besi1e.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_ai1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000053937329);   dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000152956543);   dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000190028565);   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000127261399);   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000000311516716);   dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000487939610);   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000001283539989);   dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000003169720970);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000006888026286);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000017906745704);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000055845834373);   dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000157418473982);   dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00000390717007793);   dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00001070054867380);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00001570671906508);   dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00012570581717735);   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00028045255697375);   dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00119825761019623);   dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00495147933165856);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.01922408951862946);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.02846744181881478); /* j=0  */
}


/* -------------------------------------------------------------------------
 * slc_cheb_eval_ai12 -- Chebyshev series for I1_scaled(y) - 0.375, y > 8
 * order=21 (22 coefficients). Caller passes t = 16/y - 1, y = |x|.
 * Source: bessel_I1.c ai12_data, SLATEC besi1e.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_ai12(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000001);   dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000003);   dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000008);   dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000024);   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000070);   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000215);   dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000000683);   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000002278);   dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000007969);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000029451);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000115145);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000000481750);   dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000002181028);   dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000010813528);   dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000059471480);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000000371596700);   dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000002717046423);   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000025995621993);   dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00000388256480887);   dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00011058895718900);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00976109749136147);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE( 0.02857623501828014); /* j=0  */
}

/* -------------------------------------------------------------------------
 * slc_horner_k0_poly -- degree-7 Horner polynomial for K0 small-x branch
 * Caller passes t = x*x. Source: bessel_K0.c k0_poly[8], advanpix.com.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_horner_k0_poly(slc_type x) {
    return SLC_TYPE(1.1593151565841244842077226e-01) + x * (
           SLC_TYPE(2.7898287891460317300886539e-01) + x * (
           SLC_TYPE(2.5248929932161220559969776e-02) + x * (
           SLC_TYPE(8.4603509072136578707676406e-04) + x * (
           SLC_TYPE(1.4914719243067801775856150e-05) + x * (
           SLC_TYPE(1.6271068931224552553548933e-07) + x * (
           SLC_TYPE(1.2082660336282566759313543e-09) + x *
           SLC_TYPE(6.6117104672254184399933971e-12)))))));
}

/* -------------------------------------------------------------------------
 * slc_horner_i0k_poly -- degree-6 Horner polynomial for K0 small-x log term
 * Caller passes t = 0.25*x*x. Source: bessel_K0.c i0_poly[7], advanpix.com.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_horner_i0k_poly(slc_type x) {
    return SLC_TYPE(1.0000000000000000044974165e+00) + x * (
           SLC_TYPE(2.4999999999999822316775454e-01) + x * (
           SLC_TYPE(2.7777777777892149148858521e-02) + x * (
           SLC_TYPE(1.7361111083544590676709592e-03) + x * (
           SLC_TYPE(6.9444476047072424198677755e-05) + x * (
           SLC_TYPE(1.9288265756466775034067979e-06) + x *
           SLC_TYPE(3.9908220583262192851839992e-08))))));
}

/* -------------------------------------------------------------------------
 * slc_cheb_eval_ak0 -- Chebyshev series for K0_scaled(x) - 1.203125, 1 <= x <= 8
 * order=23 (24 coefficients). Caller passes t = (16/x - 9)/7.
 * Source: bessel_K0.c ak0_data, Pavel Holoborodko.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_ak0(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.41407346762502397e-17);   dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+1.19840238501357389e-16);   dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.25737536712188186e-16);   dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+1.53202965950646914e-15);   dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.58987860393825313e-15);   dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+2.07027467168948402e-14);   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.79276979512292169e-14);   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+2.98554375218596891e-13);   dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.16614287433470780e-12);   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+4.65295609304114621e-12);   dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.90090968913069735e-11);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+7.97356101783753023e-11);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.44555485579194210e-10);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+1.54019930048919494e-09);   dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.15909210462546599e-09);   dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+3.48332306845240957e-08);   dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.78978645055651171e-07);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+9.82873709937322009e-07);   dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.86872422399215952e-06);   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+3.91085569307646836e-05);   dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.03693649396187920e-04);   dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+2.98149992004308095e-03);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.49369057710236880e-02);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-3.28737867094650101e-02); /* j=0  */
}

/* -------------------------------------------------------------------------
 * slc_cheb_eval_ak02 -- Chebyshev series for K0_scaled(x) - 1.25, x > 8
 * order=13 (14 coefficients). Caller passes t = 16/x - 1.
 * Source: bessel_K0.c ak02_data, SLATEC/dbsk0e.f.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_ak02(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.2341685117579242403e-16);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.2062198029197818278e-15);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.1927554805838956104e-14);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.1925787280589917085e-13);   dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.2074331387398347898e-12);   dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.2435018039365041128e-11);   dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.3158592997860565771e-10);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.4611182576179717883e-09);   dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.7770110438521737710e-08);   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.1567831810852310673e-06);   dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.4013614175435709729e-05);   dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.1444550931775005821e-03);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.9174852691025695311e-02);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.1201869826307592240e-01); /* j=0  */
}

/* -------------------------------------------------------------------------
 * slc_horner_k1_poly -- degree-8 Horner polynomial for K1 small-x branch
 * Caller passes t = x*x. Source: bessel_K1.c k1_poly[9], advanpix.com.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_horner_k1_poly(slc_type x) {
    return SLC_TYPE(-3.0796575782920622440538935e-01) + x * (
           SLC_TYPE(-8.5370719728650778045782736e-02) + x * (
           SLC_TYPE(-4.6421827664715603298154971e-03) + x * (
           SLC_TYPE(-1.1253607036630425931072996e-04) + x * (
           SLC_TYPE(-1.5592887702110907110292728e-06) + x * (
           SLC_TYPE(-1.4030163679125934402498239e-08) + x * (
           SLC_TYPE(-8.8718998640336832196558868e-11) + x * (
           SLC_TYPE(-4.1614323580221539328960335e-13) + x *
           SLC_TYPE(-1.5261293392975541707230366e-15))))))));
}

/* -------------------------------------------------------------------------
 * slc_horner_i1k_poly -- degree-5 Horner polynomial for K1 small-x I1 term
 * Caller passes t = 0.25*x*x. Source: bessel_K1.c i1_poly[6], advanpix.com.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_horner_i1k_poly(slc_type x) {
    return SLC_TYPE(8.3333333333333325191635191e-02) + x * (
           SLC_TYPE(6.9444444444467956461838830e-03) + x * (
           SLC_TYPE(3.4722222211230452695165215e-04) + x * (
           SLC_TYPE(1.1574075952009842696580084e-05) + x * (
           SLC_TYPE(2.7555870002088181016676934e-07) + x *
           SLC_TYPE(4.9724386164128529514040614e-09)))));
}

/* -------------------------------------------------------------------------
 * slc_cheb_eval_ak1 -- Chebyshev series for K1_scaled(x) - 1.375, 1 <= x <= 8
 * order=24 (25 coefficients). Caller passes t = (16/x - 9)/7.
 * Source: bessel_K1.c ak1_data, Pavel Holoborodko.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_ak1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.10456856122581316e-17);   dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+3.84604274446777234e-17);   dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.35460927805445606e-16);   dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+4.82994547989290473e-16);   dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.74498363492322044e-15);   dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+6.39447503964025336e-15);   dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.37950577776254432e-14);   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+9.00354564415705942e-14);   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.46936690565986409e-13);   dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+1.36386122546441926e-12);   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.48128000211158482e-12);   dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+2.25769353153867758e-11);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.55912361791375794e-11);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+4.17568808108504702e-10);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.89046270526983427e-09);   dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+8.92163994883100361e-09);   dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.42206518311557987e-08);   dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+2.32546031520101213e-07);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.31604832009487277e-06);   dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+8.18614610209334726e-06);   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.78958347598556986e-05);   dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+4.95021520115789501e-04);   dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.87070423518863640e-03);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+1.62581565017881476e-01);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(+2.07996868001418246e-01); /* j=0  */
}

/* -------------------------------------------------------------------------
 * slc_cheb_eval_ak12 -- Chebyshev series for K1_scaled(x) - 1.25, x > 8
 * order=13 (14 coefficients). Caller passes t = 16/x - 1.
 * Source: bessel_K1.c ak12_data, SLATEC/dbsk1e.f.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_type slc_cheb_eval_ak12(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.258288572982327496e-16);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.229019693071826928e-15);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.215791416161603245e-14);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.217667738799175398e-13);   dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.237201900248414417e-12);   dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.282505196102322545e-11);   dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.373299663404618524e-10);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.558533614038062498e-09);   dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.973998344138180418e-08);   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.206893921953654830e-06);   dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.577197245160724882e-05);   dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.247537067390525035e-03);   dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(+0.283288781304972094e-01);   dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(+0.637930834373900104e-01); /* j=0  */
}


// Main selector functions

DEVICE_FUNC slc_type slc_sf_bessel_J0(slc_type x) {
    slc_type y = FABS(x);
    if (y < SLC_TYPE(2.0) * SLC_TYPE(SLC_SQRT_EPSILON)) {
        return SLC_TYPE(1.0);
    } else if (y <= SLC_TYPE(4.0)) {
        return slc_cheb_eval_bj0(SLC_TYPE(0.125) * y * y - SLC_TYPE(1.0));
    } else {
        slc_type z    = SLC_TYPE(32.0) / (y * y) - SLC_TYPE(1.0);
        slc_type ca   = slc_cheb_eval_bm0(z);
        slc_type ct   = slc_cheb_eval_bth0(z);
        slc_type ampl = (SLC_TYPE(0.75) + ca) / sqrt(y);
        return ampl * slc_sf_bessel_cos_pi4(y, ct / y);
    }
}

DEVICE_FUNC slc_type slc_sf_bessel_J1(slc_type x) {
    slc_type y = FABS(x);
    if (y == SLC_TYPE(0.0)) {
        return SLC_TYPE(0.0);
    } else if (y < SLC_TYPE(2.0) * SLC_TYPE(M_SQRT2) * SLC_TYPE(SLC_SQRT_EPSILON)) {
        return SLC_TYPE(0.5) * x;
    } else if (y < SLC_TYPE(4.0)) {
        return x * (SLC_TYPE(0.25) + slc_cheb_eval_bj1(SLC_TYPE(0.125) * y * y - SLC_TYPE(1.0)));
    } else {
        slc_type z      = SLC_TYPE(32.0) / (y * y) - SLC_TYPE(1.0);
        slc_type ca     = slc_cheb_eval_bm1(z);
        slc_type ct     = slc_cheb_eval_bth1(z);
        slc_type ampl   = (SLC_TYPE(0.75) + ca) / sqrt(y);
        slc_type sign_x = (x < SLC_TYPE(0.0)) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);
        return sign_x * ampl * slc_sf_bessel_sin_pi4(y, ct / y);
    }
}

DEVICE_FUNC slc_type slc_sf_bessel_Y0(slc_type x) {
    if (x <= SLC_TYPE(0.0)) {
        return SLC_TYPE(SLC_NAN);
    } else if (x < SLC_TYPE(4.0)) {
        slc_type J0  = slc_sf_bessel_J0(x);
        slc_type c   = slc_cheb_eval_by0(SLC_TYPE(0.125) * x * x - SLC_TYPE(1.0));
        return SLC_TYPE(2.0) / SLC_TYPE(M_PI) * (log(x) - SLC_TYPE(M_LN2)) * J0
               + SLC_TYPE(0.375) + c;
    } else {
        slc_type z    = SLC_TYPE(32.0) / (x * x) - SLC_TYPE(1.0);
        slc_type c1   = slc_cheb_eval_bm0(z);
        slc_type c2   = slc_cheb_eval_bth0(z);
        slc_type ampl = (SLC_TYPE(0.75) + c1) / sqrt(x);
        return ampl * slc_sf_bessel_sin_pi4(x, c2 / x);
    }
}

DEVICE_FUNC slc_type slc_sf_bessel_Y1(slc_type x) {
    if (x <= SLC_TYPE(0.0)) {
        return SLC_TYPE(SLC_NAN);
    } else if (x < SLC_TYPE(2.0) * SLC_TYPE(SLC_SQRT_EPSILON)) {
        slc_type c = slc_cheb_eval_by1(SLC_TYPE(-1.0));
        return SLC_TYPE(2.0) / SLC_TYPE(M_PI) * log(SLC_TYPE(0.5) * x) * slc_sf_bessel_J1(x)
               + (SLC_TYPE(0.5) + c) / x;
    } else if (x < SLC_TYPE(4.0)) {
        slc_type c = slc_cheb_eval_by1(SLC_TYPE(0.125) * x * x - SLC_TYPE(1.0));
        return SLC_TYPE(2.0) / SLC_TYPE(M_PI) * log(SLC_TYPE(0.5) * x) * slc_sf_bessel_J1(x)
               + (SLC_TYPE(0.5) + c) / x;
    } else {
        slc_type z    = SLC_TYPE(32.0) / (x * x) - SLC_TYPE(1.0);
        slc_type ca   = slc_cheb_eval_bm1(z);
        slc_type ct   = slc_cheb_eval_bth1(z);
        slc_type ampl = (SLC_TYPE(0.75) + ca) / sqrt(x);
        return -ampl * slc_sf_bessel_cos_pi4(x, ct / x);
    }
}

DEVICE_FUNC slc_type slc_sf_bessel_I0(slc_type x) {
    slc_type y = FABS(x);
    if (y < SLC_TYPE(2.0) * SLC_TYPE(SLC_SQRT_EPSILON)) {
        return SLC_TYPE(1.0);
    } else if (y <= SLC_TYPE(3.0)) {
        slc_type ey = exp(y);
        slc_type c  = slc_cheb_eval_bi0(y * y / SLC_TYPE(4.5) - SLC_TYPE(1.0));
        return ey * (SLC_TYPE(2.75) + c);
    } else if (y <= SLC_TYPE(8.0)) {
        slc_type ey = exp(y);
        slc_type c  = slc_cheb_eval_ai0((SLC_TYPE(48.0) / y - SLC_TYPE(11.0)) / SLC_TYPE(5.0));
        return ey * (SLC_TYPE(0.375) + c) / sqrt(y);
    } else {
        slc_type ey = exp(y);
        slc_type c  = slc_cheb_eval_ai02(SLC_TYPE(16.0) / y - SLC_TYPE(1.0));
        return ey * (SLC_TYPE(0.375) + c) / sqrt(y);
    }
}

DEVICE_FUNC slc_type slc_sf_bessel_I1(slc_type x) {
    slc_type y = FABS(x);
    if (y < SLC_TYPE(SLC_SQRT_EPSILON)) {
        return SLC_TYPE(0.5) * x;
    } else if (y <= SLC_TYPE(3.0)) {
        slc_type ey = exp(y);
        slc_type c  = slc_cheb_eval_bi1(y * y / SLC_TYPE(4.5) - SLC_TYPE(1.0));
        return x * ey * (SLC_TYPE(0.875) + c);
    } else if (y <= SLC_TYPE(8.0)) {
        slc_type ey = exp(y);
        slc_type c  = slc_cheb_eval_ai1((SLC_TYPE(48.0) / y - SLC_TYPE(11.0)) / SLC_TYPE(5.0));
        return x * ey * (SLC_TYPE(0.375) + c) / (y * sqrt(y));
    } else {
        slc_type ey = exp(y);
        slc_type c  = slc_cheb_eval_ai12(SLC_TYPE(16.0) / y - SLC_TYPE(1.0));
        return x * ey * (SLC_TYPE(0.375) + c) / (y * sqrt(y));
    }
}

DEVICE_FUNC slc_type slc_sf_bessel_K0(slc_type x) {
    if (x <= SLC_TYPE(0.0)) {
        return SLC_TYPE(SLC_NAN);
    } else if (x < SLC_TYPE(1.0)) {
        slc_type lx = log(x);
        slc_type x2 = x * x;
        slc_type t  = SLC_TYPE(0.25) * x2;
        return slc_horner_k0_poly(x2) - lx * (SLC_TYPE(1.0) + t * slc_horner_i0k_poly(t));
    } else if (x <= SLC_TYPE(8.0)) {
        slc_type c = slc_cheb_eval_ak0((SLC_TYPE(16.0) / x - SLC_TYPE(9.0)) / SLC_TYPE(7.0));
        return exp(-x) * (SLC_TYPE(1.203125) + c) / sqrt(x);
    } else {
        slc_type c = slc_cheb_eval_ak02(SLC_TYPE(16.0) / x - SLC_TYPE(1.0));
        return exp(-x) * (SLC_TYPE(1.25) + c) / sqrt(x);
    }
}

DEVICE_FUNC slc_type slc_sf_bessel_K1(slc_type x) {
    if (x <= SLC_TYPE(0.0)) {
        return SLC_TYPE(SLC_NAN);
    } else if (x < SLC_TYPE(1.0)) {
        slc_type lx = log(x);
        slc_type x2 = x * x;
        slc_type t  = SLC_TYPE(0.25) * x2;
        slc_type i1 = SLC_TYPE(0.5) * x * (SLC_TYPE(1.0) + t * (SLC_TYPE(0.5) + t * slc_horner_i1k_poly(t)));
        return (x2 * slc_horner_k1_poly(x2) + x * lx * i1 + SLC_TYPE(1.0)) / x;
    } else if (x <= SLC_TYPE(8.0)) {
        slc_type c = slc_cheb_eval_ak1((SLC_TYPE(16.0) / x - SLC_TYPE(9.0)) / SLC_TYPE(7.0));
        return exp(-x) * (SLC_TYPE(1.375) + c) / sqrt(x);
    } else {
        slc_type c = slc_cheb_eval_ak12(SLC_TYPE(16.0) / x - SLC_TYPE(1.0));
        return exp(-x) * (SLC_TYPE(1.25) + c) / sqrt(x);
    }
}

DEVICE_FUNC slc_type slc_sf_bessel_I0_scaled(slc_type x) {
    slc_type y = FABS(x);
    if (y < SLC_TYPE(2.0) * SLC_TYPE(SLC_SQRT_EPSILON)) {
        return SLC_TYPE(1.0);
    } else if (y <= SLC_TYPE(3.0)) {
        slc_type c = slc_cheb_eval_bi0(y * y / SLC_TYPE(4.5) - SLC_TYPE(1.0));
        return exp(-y) * (SLC_TYPE(2.75) + c);
    } else if (y <= SLC_TYPE(8.0)) {
        slc_type c = slc_cheb_eval_ai0((SLC_TYPE(48.0) / y - SLC_TYPE(11.0)) / SLC_TYPE(5.0));
        return (SLC_TYPE(0.375) + c) / sqrt(y);
    } else {
        slc_type c = slc_cheb_eval_ai02(SLC_TYPE(16.0) / y - SLC_TYPE(1.0));
        return (SLC_TYPE(0.375) + c) / sqrt(y);
    }
}

DEVICE_FUNC slc_type slc_sf_bessel_I1_scaled(slc_type x) {
    slc_type y = FABS(x);
    if (y < SLC_TYPE(SLC_SQRT_EPSILON)) {
        return SLC_TYPE(0.5) * x;
    } else if (y <= SLC_TYPE(3.0)) {
        slc_type c = slc_cheb_eval_bi1(y * y / SLC_TYPE(4.5) - SLC_TYPE(1.0));
        return x * exp(-y) * (SLC_TYPE(0.875) + c);
    } else if (y <= SLC_TYPE(8.0)) {
        slc_type c = slc_cheb_eval_ai1((SLC_TYPE(48.0) / y - SLC_TYPE(11.0)) / SLC_TYPE(5.0));
        return x * (SLC_TYPE(0.375) + c) / (y * sqrt(y));
    } else {
        slc_type c = slc_cheb_eval_ai12(SLC_TYPE(16.0) / y - SLC_TYPE(1.0));
        return x * (SLC_TYPE(0.375) + c) / (y * sqrt(y));
    }
}

DEVICE_FUNC slc_type slc_sf_bessel_K0_scaled(slc_type x) {
    if (x <= SLC_TYPE(0.0)) {
        return SLC_TYPE(SLC_NAN);
    } else if (x < SLC_TYPE(1.0)) {
        slc_type lx = log(x);
        slc_type x2 = x * x;
        slc_type t  = SLC_TYPE(0.25) * x2;
        return exp(x) * (slc_horner_k0_poly(x2) - lx * (SLC_TYPE(1.0) + t * slc_horner_i0k_poly(t)));
    } else if (x <= SLC_TYPE(8.0)) {
        slc_type c = slc_cheb_eval_ak0((SLC_TYPE(16.0) / x - SLC_TYPE(9.0)) / SLC_TYPE(7.0));
        return (SLC_TYPE(1.203125) + c) / sqrt(x);
    } else {
        slc_type c = slc_cheb_eval_ak02(SLC_TYPE(16.0) / x - SLC_TYPE(1.0));
        return (SLC_TYPE(1.25) + c) / sqrt(x);
    }
}

DEVICE_FUNC slc_type slc_sf_bessel_K1_scaled(slc_type x) {
    if (x <= SLC_TYPE(0.0)) {
        return SLC_TYPE(SLC_NAN);
    } else if (x < SLC_TYPE(1.0)) {
        slc_type lx = log(x);
        slc_type x2 = x * x;
        slc_type t  = SLC_TYPE(0.25) * x2;
        slc_type i1 = SLC_TYPE(0.5) * x * (SLC_TYPE(1.0) + t * (SLC_TYPE(0.5) + t * slc_horner_i1k_poly(t)));
        return exp(x) * (x2 * slc_horner_k1_poly(x2) + x * lx * i1 + SLC_TYPE(1.0)) / x;
    } else if (x <= SLC_TYPE(8.0)) {
        slc_type c = slc_cheb_eval_ak1((SLC_TYPE(16.0) / x - SLC_TYPE(9.0)) / SLC_TYPE(7.0));
        return (SLC_TYPE(1.375) + c) / sqrt(x);
    } else {
        slc_type c = slc_cheb_eval_ak12(SLC_TYPE(16.0) / x - SLC_TYPE(1.0));
        return (SLC_TYPE(1.25) + c) / sqrt(x);
    }
}

DEVICE_FUNC slc_type slc_sf_bessel_j0(slc_type x) {
    slc_type ax = FABS(x);
    if (ax < SLC_TYPE(0.5)) {
        slc_type y = x * x;
        return SLC_TYPE(1.0) + y * (SLC_TYPE(-1.0/6.0) + y * (
                                    SLC_TYPE( 1.0/120.0) + y * (
                                    SLC_TYPE(-1.0/5040.0) + y * (
                                    SLC_TYPE( 1.0/362880.0) + y * (
                                    SLC_TYPE(-1.0/39916800.0) + y *
                                    SLC_TYPE( 1.0/6227020800.0))))));
    }
    return sin(x) / x;
}

DEVICE_FUNC slc_type slc_sf_bessel_j1(slc_type x) {
    slc_type ax = FABS(x);
    if (ax < SLC_TYPE(0.25)) {
        slc_type y   = x * x;
        slc_type sum = SLC_TYPE(1.0) + y * (SLC_TYPE(-1.0/10.0) + y * (
                                            SLC_TYPE( 1.0/280.0) + y * (
                                            SLC_TYPE(-1.0/15120.0) + y * (
                                            SLC_TYPE( 1.0/1330560.0) + y *
                                            SLC_TYPE(-1.0/172972800.0)))));
        return x / SLC_TYPE(3.0) * sum;
    }
    return (sin(x) / x - cos(x)) / x;
}

DEVICE_FUNC slc_type slc_sf_bessel_y0(slc_type x) {
    if (x <= SLC_TYPE(0.0)) return SLC_TYPE(SLC_NAN);
    return -cos(x) / x;
}

DEVICE_FUNC slc_type slc_sf_bessel_y1(slc_type x) {
    if (x <= SLC_TYPE(0.0)) return SLC_TYPE(SLC_NAN);
    if (x < SLC_TYPE(0.25)) {
        slc_type y   = x * x;
        slc_type sum = SLC_TYPE(1.0) + y * (SLC_TYPE( 1.0/2.0) + y * (
                                            SLC_TYPE(-1.0/8.0) + y * (
                                            SLC_TYPE( 1.0/144.0) + y * (
                                            SLC_TYPE(-1.0/5760.0) + y * (
                                            SLC_TYPE( 1.0/403200.0) + y *
                                            SLC_TYPE(-1.0/43545600.0))))));
        return -sum / y;
    }
    return -(cos(x) / x + sin(x)) / x;
}

/* Bessel function zeros — section 3b */

DEVICE_FUNC slc_result slc_sf_bessel_zero_J0_r(bool compute_err, slc_uint_type s)
{
    if (s == UINT(0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    /* Lether (1996) Pade rational approximation R33 */
    const slc_type P0 = SLC_TYPE(1567450796.0/12539606369.0);
    const slc_type P1 = SLC_TYPE(8903660.0/2365861.0);
    const slc_type P2 = SLC_TYPE(10747040.0/536751.0);
    const slc_type P3 = SLC_TYPE(17590991.0/1696654.0);
    const slc_type Q0 = SLC_TYPE(1.0);
    const slc_type Q1 = SLC_TYPE(29354255.0/954518.0);
    const slc_type Q2 = SLC_TYPE(76900001.0/431847.0);
    const slc_type Q3 = SLC_TYPE(67237052.0/442411.0);
    slc_type beta   = (slc_type(s) - SLC_TYPE(0.25)) * SLC_TYPE(M_PI);
    slc_type bi2    = SLC_TYPE(1.0) / (beta * beta);
    slc_type R33num = P0 + bi2 * (P1 + bi2 * (P2 + P3 * bi2));
    slc_type R33den = Q0 + bi2 * (Q1 + bi2 * (Q2 + Q3 * bi2));
    slc_type val    = beta + R33num / (R33den * beta);
#ifdef SLC_DOUBLE
    slc_type err = compute_err ? FABS(SLC_TYPE(3.0e-15) * val) : SLC_TYPE(0.0);
#else
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#endif
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_bessel_zero_J0(slc_uint_type s) { return slc_sf_bessel_zero_J0_r(false, s).x; }
DEVICE_FUNC slc_result slc_sf_bessel_zero_J1_r(bool compute_err, slc_uint_type s)
{
    if (s == UINT(0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    /* Branders et al. (1981) rational approximation */
    const slc_type a0 = SLC_TYPE(-0.362804405737084);
    const slc_type a1 = SLC_TYPE( 0.120341279038597);
    const slc_type a2 = SLC_TYPE( 0.439454547101171e-01);
    const slc_type a3 = SLC_TYPE( 0.159340088474713e-02);
    const slc_type b0 = SLC_TYPE( 1.0);
    const slc_type b1 = SLC_TYPE(-0.325641790801361);
    const slc_type b2 = SLC_TYPE(-0.117453445968927);
    const slc_type b3 = SLC_TYPE(-0.424906902601794e-02);
    slc_type beta  = (slc_type(s) + SLC_TYPE(0.25)) * SLC_TYPE(M_PI);
    slc_type bi2   = SLC_TYPE(1.0) / (beta * beta);
    slc_type Rnum  = a3 + bi2 * (a2 + bi2 * (a1 + bi2 * a0));
    slc_type Rden  = b3 + bi2 * (b2 + bi2 * (b1 + bi2 * b0));
    slc_type val   = beta * (SLC_TYPE(1.0) + (Rnum / Rden) * bi2);
#ifdef SLC_DOUBLE
    slc_type err = compute_err ? FABS(SLC_TYPE(2.0e-14) * val) : SLC_TYPE(0.0);
#else
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#endif
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_bessel_zero_J1(slc_uint_type s) { return slc_sf_bessel_zero_J1_r(false, s).x; }


/* =========================================================================
 * Internal helpers for integer-order Bessel functions — section 3c
 * ========================================================================= */

/* Recurrence / CF helpers */

DEVICE_FUNC slc_result slc_bessel_IJ_taylor(slc_type nu, slc_type x, int sign, int kmax)
{
    /* A&S 9.1.10 (J) / 9.6.7 (I):  Jν(x) or Iν(x) = prefactor · Σ y^k/((ν+1)···(ν+k)·k!)
     * prefactor = (x/2)^ν / Γ(ν+1),  y = sign·(x/2)²,  sign=-1→J, +1→I
     * GSL splits prefactor into integer+fractional parts for large-ν stability, but this
     * path is only reached for small x, so uniform log-space gives the same accuracy. */

    if (nu < SLC_TYPE(0.0) || x < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

    if (x == SLC_TYPE(0.0)) {
        slc_type val = (nu == SLC_TYPE(0.0)) ? SLC_TYPE(1.0) : SLC_TYPE(0.0);
        return SLC_RESULT(val, SLC_TYPE(0.0));
    }

#ifdef SLC_DOUBLE
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    /* prefactor = (x/2)^ν / Γ(ν+1) via log-space */
    slc_type half_x     = SLC_TYPE(0.5) * x;
    slc_result lg       = slc_sf_lngamma_r(true, false, nu + SLC_TYPE(1.0));
    slc_type ln_pre     = nu * log(half_x) - lg.x;
    slc_type ln_pre_err = eps_mach * (FABS(nu * log(half_x)) + FABS(lg.x)) + lg.y;
    slc_type pre        = exp(ln_pre);
    slc_type pre_err    = FABS(pre) * ln_pre_err;

    /* series sum: term_{k} = term_{k-1} · y / ((ν+k)·k),  term_0 = 1 */
    slc_type y    = SLC_TYPE(sign) * half_x * half_x;
    slc_type term = SLC_TYPE(1.0);
    slc_type sum  = SLC_TYPE(1.0);
    for (int k = 1; k <= kmax; k++) {
        term *= y / (SLC_TYPE(k) * (nu + SLC_TYPE(k)));
        sum  += term;
        if (FABS(term) < FABS(sum) * eps_mach) break;
    }
    slc_type sum_err = eps_mach * FABS(sum);

    slc_type val = pre * sum;
    slc_type err = FABS(sum) * pre_err + FABS(pre) * sum_err;
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_result slc_bessel_J_CF1(slc_type nu, slc_type x)
{
    /* Wallis continued-fraction evaluation of J_{ν+1}/J_ν.
     * Returns .x = ratio, .y = sign(J_ν).
     * GSL notes an error term should accompany the ratio but does not provide one;
     * .y carries the sign instead — callers must not treat it as an error estimate. */

#ifdef SLC_DOUBLE
    const slc_type RECUR_BIG   = SLC_TYPE(SLC_SQRT_DBL_MAX);
    const slc_type RECUR_SMALL = SLC_TYPE(SLC_SQRT_DBL_MIN);
    const slc_type eps_mach    = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type RECUR_BIG   = SLC_TYPE(SLC_SQRT_FLT_MAX);
    const slc_type RECUR_SMALL = SLC_TYPE(SLC_SQRT_FLT_MIN);
    const slc_type eps_mach    = SLC_TYPE(SLC_EPSILON);
#endif
    const int maxiter = 10000;

    /* Seed the three-term Wallis recurrence: A_{-1}=1, B_{-1}=0, A_0=0, B_0=1 */
    slc_type Anm2 = SLC_TYPE(1.0);
    slc_type Bnm2 = SLC_TYPE(0.0);
    slc_type Anm1 = SLC_TYPE(0.0);
    slc_type Bnm1 = SLC_TYPE(1.0);
    slc_type a1   = x / (SLC_TYPE(2.0) * (nu + SLC_TYPE(1.0)));
    slc_type An   = Anm1 + a1 * Anm2;
    slc_type Bn   = Bnm1 + a1 * Bnm2;
    slc_type fn   = An / Bn;
    slc_type dn   = a1;
    slc_type s    = SLC_TYPE(1.0);

    for (int n = 2; n <= maxiter; n++) {
        Anm2 = Anm1;
        Bnm2 = Bnm1;
        Anm1 = An;
        Bnm1 = Bn;

        slc_type sn  = SLC_TYPE(n);
        slc_type an  = -(x * x) / (SLC_TYPE(4.0) * (nu + sn - SLC_TYPE(1.0)) * (nu + sn));
        An = Anm1 + an * Anm2;
        Bn = Bnm1 + an * Bnm2;

        /* Rescale to prevent overflow/underflow in the numerator/denominator */
        if (FABS(An) > RECUR_BIG || FABS(Bn) > RECUR_BIG) {
            An   /= RECUR_BIG;  Bn   /= RECUR_BIG;
            Anm1 /= RECUR_BIG;  Bnm1 /= RECUR_BIG;
            Anm2 /= RECUR_BIG;
        } else if (FABS(An) < RECUR_SMALL || FABS(Bn) < RECUR_SMALL) {
            An   /= RECUR_SMALL;  Bn   /= RECUR_SMALL;
            Anm1 /= RECUR_SMALL;  Bnm1 /= RECUR_SMALL;
            Anm2 /= RECUR_SMALL;  Bnm2 /= RECUR_SMALL;
        }

        slc_type old_fn = fn;
        fn = An / Bn;
        slc_type del = old_fn / fn;

        /* Track sign changes in the CF denominators */
        dn = SLC_TYPE(1.0) / (SLC_TYPE(2.0) * (nu + sn) / x - dn);
        if (dn < SLC_TYPE(0.0)) s = -s;

        if (FABS(del - SLC_TYPE(1.0)) < SLC_TYPE(2.0) * eps_mach) break;
    }

    return SLC_RESULT(fn, s);
}

DEVICE_FUNC slc_type slc_bessel_I_CF1_ser(slc_type nu, slc_type x)
{
    /* Gautschi (Euler) equivalent series for I_{ν+1}/I_ν (GSL bessel.c:637).
     * a_k = (x/2)² / ((ν+k)(ν+k+1))
     * ρ_k = -a_k(1+ρ_{k-1}) / (1 + a_k(1+ρ_{k-1})),  ρ_0 = 0
     * t_k = t_{k-1}·ρ_k,  t_0 = 1
     * ratio = x/(2(ν+1)) · Σ t_k
     * Unlike J_CF1, a_k is always positive so no sign tracking is needed. */

#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    const int maxk = 20000;

    slc_type tk   = SLC_TYPE(1.0);
    slc_type sum  = SLC_TYPE(1.0);
    slc_type rhok = SLC_TYPE(0.0);

    for (int k = 1; k < maxk; k++) {
        slc_type sk  = SLC_TYPE(k);
        slc_type ak  = SLC_TYPE(0.25) * (x / (nu + sk)) * (x / (nu + sk + SLC_TYPE(1.0)));
        rhok = -ak * (SLC_TYPE(1.0) + rhok) / (SLC_TYPE(1.0) + ak * (SLC_TYPE(1.0) + rhok));
        tk  *= rhok;
        sum += tk;
        if (FABS(tk) < FABS(sum) * eps_mach) break;
    }

    return x / (SLC_TYPE(2.0) * (nu + SLC_TYPE(1.0))) * sum;
}

DEVICE_FUNC slc_type slc_bessel_il_CF1(int l, slc_type x)
{
    /* Gautschi series for i_{l+1}/i_l (GSL bessel_i.c:37).
     * Specialisation of I_CF1_ser at ν = l+½: with ν half-integer,
     * a_k = (x/2)²/((ν+k)(ν+k+1)) reduces to x²/((2l+2k+1)(2l+2k+3)),
     * and the prefactor x/(2(ν+1)) becomes x/(2l+3) — both in pure integers.
     * GSL passes threshold as a parameter; here it is hardcoded to eps_mach
     * since all callers use GSL_DBL_EPSILON. kmax follows GSL's 2000 (vs 20000
     * for the general I_CF1_ser) as spherical orders converge faster. */

#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    const int kmax = 2000;

    slc_type tk   = SLC_TYPE(1.0);
    slc_type sum  = SLC_TYPE(1.0);
    slc_type rhok = SLC_TYPE(0.0);

    for (int k = 1; k <= kmax; k++) {
        slc_type denom1 = SLC_TYPE(2 * l + 1 + 2 * k);
        slc_type denom2 = SLC_TYPE(2 * l + 3 + 2 * k);
        slc_type ak     = (x / denom1) * (x / denom2);
        rhok = -ak * (SLC_TYPE(1.0) + rhok) / (SLC_TYPE(1.0) + ak * (SLC_TYPE(1.0) + rhok));
        tk  *= rhok;
        sum += tk;
        if (FABS(tk) < FABS(sum) * eps_mach) break;
    }

    return x / SLC_TYPE(2 * l + 3) * sum;
}

/* Large-x and Olver uniform asymptotics */

DEVICE_FUNC slc_result slc_bessel_Jnu_asympx(slc_type nu, slc_type x)
{
    /* Hankel's asymptotic expansion A&S 9.2.5; valid for x >> ν²+1.
     * Jν(x) ≈ √(2/πx) · [P·cos(χ) − Q·sin(χ)],  χ = x − (ν/2 + 1/4)π,  μ = 4ν²
     * P accumulates even-index terms (k=0,2,4,...), Q odd-index (k=1,3,5,...).
     * GSL uses double k as a float counter; replaced with int k here — same semantics,
     * cleaner integer arithmetic for (2k−1)² without float rounding. */

#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    slc_type mu  = SLC_TYPE(4.0) * nu * nu;
    slc_type chi = x - (SLC_TYPE(0.5) * nu + SLC_TYPE(0.25)) * SLC_TYPE(M_PI);

    slc_type P = SLC_TYPE(0.0);
    slc_type Q = SLC_TYPE(0.0);
    slc_type t = SLC_TYPE(1.0);
    bool convP = false;
    bool convQ = false;

    int k = 0;
    do {
        /* P-term: on k=0 t stays 1; for k>0 multiply by the even-step factor */
        if (k > 0)
            t *= -(mu - SLC_TYPE((2*k-1)*(2*k-1))) / (SLC_TYPE(k) * SLC_TYPE(8.0) * x);
        convP = FABS(t) < eps_mach * FABS(P);
        P += t;
        k++;

        /* Q-term */
        t *= (mu - SLC_TYPE((2*k-1)*(2*k-1))) / (SLC_TYPE(k) * SLC_TYPE(8.0) * x);
        convQ = FABS(t) < eps_mach * FABS(Q);
        Q += t;

        if (convP && convQ && SLC_TYPE(k) > nu * SLC_TYPE(0.5)) break;
        k++;
    } while (k < 1000);

    slc_type pre = sqrt(SLC_TYPE(2.0) / (SLC_TYPE(M_PI) * x));
    slc_type c   = cos(chi);
    slc_type s   = sin(chi);

    slc_type val = pre * (c * P - s * Q);
    /* Error accounts for series truncation and phase loss at large x (GSL note) */
    slc_type err = pre * eps_mach * (FABS(c * P) + FABS(s * Q) + FABS(t)) * (SLC_TYPE(1.0) + FABS(x));
    return SLC_RESULT(val, err);
}



/* Olver uniform asymptotic expansion for Jν(x), A&S 9.3.35.
 * Requires Airy function slc_sf_airy_Ai_r (stub until airy.inc is implemented).
 * GSL accuracy: ν=2 → 6D, ν=5 → 8D, ν=10 → 10D, ν=20 → 13D */
DEVICE_FUNC slc_result slc_bessel_Jnu_asymp_Olver(slc_type nu, slc_type x)
{
    if (x <= SLC_TYPE(0.0) || nu <= SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    slc_type z    = x / nu;
    slc_type crnu = pow(nu, SLC_TYPE(1.0 / 3.0));
    slc_type nu3  = nu * nu * nu;
    slc_type nu11 = nu3 * nu3 * nu3 * nu * nu;

    slc_type zeta, abs_zeta, pre;

    if (FABS(SLC_TYPE(1.0) - z) < SLC_TYPE(0.02)) {
        /* near turning point: Horner expansion avoids cancellation in computing ζ(z), z≈1 (GSL bessel_olver.c) */
        slc_type a  = SLC_TYPE(1.0) - z;
        slc_type c0 = SLC_TYPE(1.25992104989487316476721060728);
        slc_type c1 = SLC_TYPE(0.37797631496846194943016318218);
        slc_type c2 = SLC_TYPE(0.230385563409348235843147082474);
        slc_type c3 = SLC_TYPE(0.165909603649648694839821892031);
        slc_type c4 = SLC_TYPE(0.12931387086451008907);
        slc_type c5 = SLC_TYPE(0.10568046188858133991);
        slc_type c6 = SLC_TYPE(0.08916997952268186978);
        slc_type c7 = SLC_TYPE(0.07700014900618802456);
        pre      = c0 + a*(c1 + a*(c2 + a*(c3 + a*(c4 + a*(c5 + a*(c6 + a*c7))))));
        zeta     = a * pre;
        pre      = sqrt(SLC_TYPE(2.0) * sqrt(pre / (SLC_TYPE(1.0) + z)));
        abs_zeta = FABS(zeta);
    } else if (z < SLC_TYPE(1.0)) {
        slc_type rt = sqrt(SLC_TYPE(1.0) - z*z);
        abs_zeta    = pow(SLC_TYPE(1.5) * (log((SLC_TYPE(1.0) + rt) / z) - rt), SLC_TYPE(2.0 / 3.0));
        zeta        = abs_zeta;
        pre         = sqrt(SLC_TYPE(2.0) * sqrt(abs_zeta / (rt * rt)));
    } else {
        /* z > 1 */
        slc_type rt = z * sqrt(SLC_TYPE(1.0) - SLC_TYPE(1.0) / (z * z));
        abs_zeta    = pow(SLC_TYPE(1.5) * (rt - acos(SLC_TYPE(1.0) / z)), SLC_TYPE(2.0 / 3.0));
        zeta        = -abs_zeta;
        pre         = sqrt(SLC_TYPE(2.0) * sqrt(abs_zeta / (rt * rt)));
    }

    slc_result asum_r = slc_olver_Asum(nu, z, abs_zeta);
    slc_type   bsum   = slc_olver_Bsum(nu, z, abs_zeta);

    slc_type   arg = crnu * crnu * zeta;
    slc_result ai  = slc_sf_airy_Ai_r(true, arg);
    slc_result aip = slc_sf_airy_Ai_deriv_r(true, arg);

    slc_type val  = pre * (ai.x * asum_r.x / crnu + aip.x * bsum / (nu * crnu * crnu));
    slc_type err  = pre * ai.y * FABS(asum_r.x / crnu);
    err          += pre * FABS(ai.x) * asum_r.y / crnu;
    err          += pre * FABS(ai.x * asum_r.x) / (crnu * nu11);
    err          += SLC_TYPE(8.0) * eps_mach * FABS(val);
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_result slc_bessel_Ynu_asympx(slc_type nu, slc_type x)
{
    /* Amplitude+phase form A&S 9.2.5 for Yν; uses asymp_Mnu_e and
     * asymp_thetanu_corr_e from GSL bessel_amp_phase.c (inlined here).
     * Valid for x >> ν²+1.
     * Unlike slc_bessel_Jnu_asympx (P/Q series with convergence test),
     * GSL uses the two-term amplitude/phase expansion for Y. */

#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    slc_type r   = SLC_TYPE(2.0) * nu / x;
    slc_type r2  = r * r;
    slc_type xi2 = SLC_TYPE(1.0) / (x * x);

    /* asymp_Mnu_e: Mν(x) = √(2/(πx) · (1 + term1 + term2)) */
    slc_type a_term1 = (r2 - xi2) / SLC_TYPE(8.0);
    slc_type a_term2 = (r2 - xi2) * (r2 - SLC_TYPE(9.0) * xi2) * SLC_TYPE(3.0) / SLC_TYPE(128.0);
    slc_type ampl    = sqrt(SLC_TYPE(2.0) / (SLC_TYPE(M_PI) * x) * (SLC_TYPE(1.0) + a_term1 + a_term2));

    /* asymp_thetanu_corr_e: θν(x) = −π/4 + x·(r²−1/x²)/8 + x·(r²−1/x²)·(r²−25/x²)/384 */
    slc_type p_term1 = x * (r2 - xi2) / SLC_TYPE(8.0);
    slc_type p_term2 = x * (r2 - xi2) * (r2 - SLC_TYPE(25.0) * xi2) / SLC_TYPE(384.0);
    slc_type theta   = -SLC_TYPE(0.25) * SLC_TYPE(M_PI) + p_term1 + p_term2;

    /* Yν(x) = Mν · sin(x − νπ/2 + θν); angle split as in GSL */
    slc_type chi          = -SLC_TYPE(0.5) * nu * SLC_TYPE(M_PI) + theta;
    slc_type sin_x        = sin(x);
    slc_type cos_x        = cos(x);
    slc_type sin_chi      = sin(chi);
    slc_type cos_chi      = cos(chi);
    slc_type sin_term     = sin_x * cos_chi + sin_chi * cos_x;
    slc_type sin_term_mag = FABS(sin_x * cos_chi) + FABS(sin_chi * cos_x);

    slc_type val = ampl * sin_term;
    slc_type err = FABS(ampl) * eps_mach * sin_term_mag
                 + FABS(val) * SLC_TYPE(2.0) * eps_mach;

    /* Phase-loss error scaling at large x (GSL bessel.c lines 283-288) */
    slc_type ax      = FABS(x);
    slc_type sqrt_ep = sqrt(eps_mach);
    if (ax > SLC_TYPE(1.0) / eps_mach)
        err *= SLC_TYPE(0.5) * ax;
    else if (ax > SLC_TYPE(1.0) / sqrt_ep)
        err *= SLC_TYPE(256.0) * ax * sqrt_ep;

    return SLC_RESULT(val, err);
}

/* Olver uniform asymptotic expansion for Yν(x), A&S 9.3.36.
 * Identical structure to Jnu_asymp_Olver (same zeta/pre/Asum/Bsum computation)
 * but uses Bi/Bi' instead of Ai/Ai', and the result is negated.
 * GSL accuracy: same as Jnu_asymp_Olver (ν=2→6D, ν=5→8D, ν=10→10D, ν=20→13D).
 * Note: GSL writes the z>1 pre-factor as sqrt(2*sqrt(abs_zeta)/rt) which is
 * algebraically equal to Jnu's sqrt(2*sqrt(abs_zeta/(rt*rt))); kept as-is. */
DEVICE_FUNC slc_result slc_bessel_Ynu_asymp_Olver(slc_type nu, slc_type x)
{
    if (x <= SLC_TYPE(0.0) || nu <= SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    slc_type z    = x / nu;
    slc_type crnu = pow(nu, SLC_TYPE(1.0 / 3.0));
    slc_type nu3  = nu * nu * nu;
    slc_type nu11 = nu3 * nu3 * nu3 * nu * nu;

    slc_type zeta, abs_zeta, pre;

    if (FABS(SLC_TYPE(1.0) - z) < SLC_TYPE(0.02)) {
        slc_type a  = SLC_TYPE(1.0) - z;
        slc_type c0 = SLC_TYPE(1.25992104989487316476721060728);
        slc_type c1 = SLC_TYPE(0.37797631496846194943016318218);
        slc_type c2 = SLC_TYPE(0.230385563409348235843147082474);
        slc_type c3 = SLC_TYPE(0.165909603649648694839821892031);
        slc_type c4 = SLC_TYPE(0.12931387086451008907);
        slc_type c5 = SLC_TYPE(0.10568046188858133991);
        slc_type c6 = SLC_TYPE(0.08916997952268186978);
        slc_type c7 = SLC_TYPE(0.07700014900618802456);
        pre      = c0 + a*(c1 + a*(c2 + a*(c3 + a*(c4 + a*(c5 + a*(c6 + a*c7))))));
        zeta     = a * pre;
        pre      = sqrt(SLC_TYPE(2.0) * sqrt(pre / (SLC_TYPE(1.0) + z)));
        abs_zeta = FABS(zeta);
    } else if (z < SLC_TYPE(1.0)) {
        slc_type rt = sqrt(SLC_TYPE(1.0) - z*z);
        abs_zeta    = pow(SLC_TYPE(1.5) * (log((SLC_TYPE(1.0) + rt) / z) - rt), SLC_TYPE(2.0 / 3.0));
        zeta        = abs_zeta;
        pre         = sqrt(SLC_TYPE(2.0) * sqrt(abs_zeta / (rt * rt)));
    } else {
        slc_type rt = z * sqrt(SLC_TYPE(1.0) - SLC_TYPE(1.0) / (z * z));
        abs_zeta    = pow(SLC_TYPE(1.5) * (rt - acos(SLC_TYPE(1.0) / z)), SLC_TYPE(2.0 / 3.0));
        zeta        = -abs_zeta;
        pre         = sqrt(SLC_TYPE(2.0) * sqrt(abs_zeta) / rt); /* GSL form; equals sqrt(2*sqrt(abs_zeta/rt²)) */
    }

    slc_result asum_r = slc_olver_Asum(nu, z, abs_zeta);
    slc_type   bsum   = slc_olver_Bsum(nu, z, abs_zeta);

    slc_type   arg = crnu * crnu * zeta;
    slc_result bi  = slc_sf_airy_Bi_r(true, arg);
    slc_result bip = slc_sf_airy_Bi_deriv_r(true, arg);

    slc_type val  = -pre * (bi.x * asum_r.x / crnu + bip.x * bsum / (nu * crnu * crnu));
    slc_type err  =  pre * bi.y * FABS(asum_r.x / crnu);
    err          +=  pre * FABS(bi.x) * asum_r.y / crnu;
    err          +=  pre * FABS(bi.x * asum_r.x) / (crnu * nu11);
    err          +=  SLC_TYPE(8.0) * eps_mach * FABS(val);
    return SLC_RESULT(val, err);
}



/* ν→∞ uniform asymptotic for e^{-x}·Iν(x), A&S 9.7.7.
 * GSL reference: gsl_sf_bessel_Inu_scaled_asymp_unif_e (bessel.c).
 * Valid uniformly for x > 0, ν → ∞.
 * Uses Debye series u1..u5 (helpers in bessel_debye.inc); u6 term omitted
 * (commented out in GSL) — its contribution is captured in the truncation error term.
 * GSL splits exp evaluation for overflow safety via gsl_sf_exp_e; here we call exp()
 * directly and absorb the missing exp-error contribution into 2ε·|val|. */
DEVICE_FUNC slc_result slc_bessel_Inu_scaled_asymp_unif(slc_type nu, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    slc_type z         = x / nu;
    slc_type root_term = sqrt(SLC_TYPE(1.0) + z*z);         /* hypot(1, z) */
    slc_type pre       = SLC_TYPE(1.0) / sqrt(SLC_TYPE(2.0) * SLC_TYPE(M_PI) * nu * root_term);
    slc_type eta       = root_term + log(z / (SLC_TYPE(1.0) + root_term));

    /* Exponent: exact form when z is moderate; large-z approximation avoids
     * cancellation in -z + eta when z → ∞ (GSL threshold: z < 1/cbrt(ε)). */
    slc_type cbrt_eps = pow(eps_mach, SLC_TYPE(1.0 / 3.0));
    slc_type ex_arg;
    if (z < SLC_TYPE(1.0) / cbrt_eps)
        ex_arg = nu * (-z + eta);
    else
        ex_arg = -SLC_TYPE(0.5) * nu / z * (SLC_TYPE(1.0) - SLC_TYPE(1.0) / (SLC_TYPE(12.0) * z*z));

    slc_type ex_val = exp(ex_arg);

    slc_type t   = SLC_TYPE(1.0) / root_term;
    slc_type nu2 = nu  * nu;
    slc_type nu3 = nu2 * nu;
    slc_type nu4 = nu2 * nu2;
    slc_type nu5 = nu4 * nu;
    slc_type nu6 = nu3 * nu3;

    slc_type sum = SLC_TYPE(1.0)
                 + slc_debye_u1(t) / nu
                 + slc_debye_u2(t) / nu2
                 + slc_debye_u3(t) / nu3
                 + slc_debye_u4(t) / nu4
                 + slc_debye_u5(t) / nu5;

    slc_type val = pre * ex_val * sum;
    slc_type err = pre * ex_val / nu6;        /* Debye truncation (u6 term) */
    err         += SLC_TYPE(2.0) * eps_mach * FABS(val);
    return SLC_RESULT(val, err);
}

/* Large-x asymptotic for e^x·Kν(x), A&S 9.7.2; valid for x >> ν²+1.
 * GSL reference: gsl_sf_bessel_Knu_scaled_asympx_e (bessel.c). */
DEVICE_FUNC slc_result slc_bessel_Knu_scaled_asympx(slc_type nu, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    slc_type mu   = SLC_TYPE(4.0) * nu * nu;
    slc_type mum1 = mu - SLC_TYPE(1.0);
    slc_type mum9 = mu - SLC_TYPE(9.0);
    slc_type pre  = sqrt(SLC_TYPE(M_PI) / (SLC_TYPE(2.0) * x));
    slc_type r    = nu / x;
    slc_type val  = pre * (SLC_TYPE(1.0) + mum1 / (SLC_TYPE(8.0)*x) + mum1*mum9 / (SLC_TYPE(128.0)*x*x));
    slc_type err  = SLC_TYPE(2.0) * eps_mach * FABS(val) + pre * FABS(SLC_TYPE(0.1)*r*r*r);
    return SLC_RESULT(val, err);
}

/* ν→∞ uniform asymptotic for e^x·Kν(x), A&S 9.7.8.
 * GSL reference: gsl_sf_bessel_Knu_scaled_asymp_unif_e (bessel.c).
 * Mirrors Inu_scaled_asymp_unif with three sign changes:
 *   pre uses √(π/2νrt) vs 1/√(2πνrt), ex_arg is ν(z−η) vs ν(η−z),
 *   and the Debye sum alternates signs (−u1, +u2, −u3, +u4, −u5). */
DEVICE_FUNC slc_result slc_bessel_Knu_scaled_asymp_unif(slc_type nu, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    slc_type z         = x / nu;
    slc_type root_term = sqrt(SLC_TYPE(1.0) + z*z);         /* hypot(1, z) */
    slc_type pre       = sqrt(SLC_TYPE(M_PI) / (SLC_TYPE(2.0) * nu * root_term));
    slc_type eta       = root_term + log(z / (SLC_TYPE(1.0) + root_term));

    slc_type cbrt_eps = pow(eps_mach, SLC_TYPE(1.0 / 3.0));
    slc_type ex_arg;
    if (z < SLC_TYPE(1.0) / cbrt_eps)
        ex_arg = nu * (z - eta);
    else
        ex_arg = SLC_TYPE(0.5) * nu / z * (SLC_TYPE(1.0) + SLC_TYPE(1.0) / (SLC_TYPE(12.0) * z*z));

    slc_type ex_val = exp(ex_arg);

    slc_type t   = SLC_TYPE(1.0) / root_term;
    slc_type nu2 = nu  * nu;
    slc_type nu3 = nu2 * nu;
    slc_type nu4 = nu2 * nu2;
    slc_type nu5 = nu4 * nu;
    slc_type nu6 = nu3 * nu3;

    slc_type sum = SLC_TYPE(1.0)
                 - slc_debye_u1(t) / nu
                 + slc_debye_u2(t) / nu2
                 - slc_debye_u3(t) / nu3
                 + slc_debye_u4(t) / nu4
                 - slc_debye_u5(t) / nu5;

    slc_type val = pre * ex_val * sum;
    slc_type err = pre * ex_val / nu6;
    err         += SLC_TYPE(2.0) * eps_mach * FABS(val);
    return SLC_RESULT(val, err);
}

/* Small-x series helpers */

/* Small-x series for Yn(x), n >= 1; A&S 9.1.11.
 * GSL reference: bessel_Yn_small_x (bessel_Yn.c).
 *
 * term1 = -(x/2)^{-n} * (n-1)!/π  *  Σ_{k=0}^{n-1} (x²/4)^k / (k! * (n-k-1)!)
 * term2 = -(x/2)^n   / π          *  Σ_{k=0}^{19}  (-x²/4)^k * (ψ(k+1)+ψ(n+k+1)-2ln(x/2)) / (k!*(n+k)!)
 *
 * GSL calls gsl_sf_lnfact_e / gsl_sf_psi_int_e / gsl_sf_fact_e; all inlined here
 * via iterative loops since n is always a small integer in practice. */
DEVICE_FUNC slc_result slc_bessel_Yn_small_x(int n, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
    const slc_type LOG_MAX  = SLC_TYPE(709.0);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
    const slc_type LOG_MAX  = SLC_TYPE(88.0);
#endif

    slc_type y      = SLC_TYPE(0.25) * x * x;
    slc_type ln_x_2 = log(SLC_TYPE(0.5) * x);

    /* lnfact(n-1) = ln((n-1)!) computed iteratively */
    slc_type ln_nm1_fact = SLC_TYPE(0.0);
    for (int j = 1; j <= n-1; j++)
        ln_nm1_fact += log(SLC_TYPE(j));

    slc_type ln_pre1 = SLC_TYPE(-n) * ln_x_2 + ln_nm1_fact;
    if (ln_pre1 > LOG_MAX - SLC_TYPE(3.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

    /* term1: finite sum with n terms (k = 0 .. n-1) */
    slc_type sum1   = SLC_TYPE(1.0);
    slc_type k_term = SLC_TYPE(1.0);
    for (int k = 1; k <= n-1; k++) {
        k_term *= y / (SLC_TYPE(k) * SLC_TYPE(n - k));
        sum1   += k_term;
    }
    slc_type term1 = -exp(ln_pre1) * sum1 / SLC_TYPE(M_PI);

    /* term2: digamma power series (20 terms) */
    slc_type pre2  = -exp(SLC_TYPE(n) * ln_x_2) / SLC_TYPE(M_PI);
    slc_type term2 = SLC_TYPE(0.0);
    if (FABS(pre2) > SLC_TYPE(0.0)) {
        /* ψ(n) for integer n: ψ(n) = −γ + H_{n−1} */
        slc_type psi_n = -SLC_TYPE(M_EULER);
        for (int k = 1; k <= n-1; k++)
            psi_n += SLC_TYPE(1.0) / SLC_TYPE(k);

        /* npk_fact = n!; then iterated as (n+k)! in the loop */
        slc_type npk_fact = SLC_TYPE(1.0);
        for (int k = 1; k <= n; k++)
            npk_fact *= SLC_TYPE(k);

        slc_type psi_kp1   = -SLC_TYPE(M_EULER);                       /* ψ(1) = ψ(0+1) */
        slc_type psi_npkp1 = psi_n + SLC_TYPE(1.0) / SLC_TYPE(n);     /* ψ(n+1) */
        slc_type k_fact    = SLC_TYPE(1.0);                             /* 0! */
        slc_type yk        = SLC_TYPE(1.0);                             /* (−y)^0 */

        slc_type sum2 = (psi_kp1 + psi_npkp1 - SLC_TYPE(2.0)*ln_x_2) / npk_fact;
        for (int k = 1; k < 20; k++) {
            psi_kp1   += SLC_TYPE(1.0) / SLC_TYPE(k);
            psi_npkp1 += SLC_TYPE(1.0) / SLC_TYPE(n + k);
            k_fact    *= SLC_TYPE(k);
            npk_fact  *= SLC_TYPE(n + k);
            yk        *= -y;
            sum2      += yk * (psi_kp1 + psi_npkp1 - SLC_TYPE(2.0)*ln_x_2)
                             / (k_fact * npk_fact);
        }
        term2 = pre2 * sum2;
    }

    slc_type val = term1 + term2;
    slc_type err = eps_mach * (FABS(ln_pre1) * FABS(term1) + FABS(term2))
                 + SLC_TYPE(2.0) * eps_mach * FABS(val);
    return SLC_RESULT(val, err);
}

/* Small-x scaled series for Kₙ(x), n >= 1; A&S 9.6.11.
 * GSL reference: bessel_Kn_scaled_small_x (bessel_Kn.c).
 *
 * term1 =       0.5*(x/2)^{-n}*(n-1)!  *  Σ_{k=0}^{n-1} (-x²/4)^k / (k!*(n-k-1)!)
 * term2 = (-1)^n * 0.5*(x/2)^n         *  Σ_{k=0}^{19}  (x²/4)^k * (ψ(k+1)+ψ(n+k+1)-2ln(x/2)) / (k!*(n+k)!)
 * result = exp(x) * (term1 + term2)      [exp(x) gives the scaled Kₙ]
 *
 * Differs from slc_bessel_Yn_small_x: term1 uses -y (alternating) and term2 uses +y
 * (non-alternating); coefficients are 0.5 instead of -1/π; odd-n sign flip on term2. */
DEVICE_FUNC slc_result slc_bessel_Kn_scaled_small_x(int n, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
    const slc_type LOG_MAX  = SLC_TYPE(709.0);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
    const slc_type LOG_MAX  = SLC_TYPE(88.0);
#endif

    slc_type y      = SLC_TYPE(0.25) * x * x;
    slc_type ln_x_2 = log(SLC_TYPE(0.5) * x);

    /* lnfact(n-1) = ln((n-1)!) */
    slc_type ln_nm1_fact = SLC_TYPE(0.0);
    for (int j = 1; j <= n-1; j++)
        ln_nm1_fact += log(SLC_TYPE(j));

    slc_type ln_pre1 = SLC_TYPE(-n) * ln_x_2 + ln_nm1_fact;
    if (ln_pre1 > LOG_MAX - SLC_TYPE(3.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

    /* term1: finite alternating sum (k_term *= -y) */
    slc_type sum1   = SLC_TYPE(1.0);
    slc_type k_term = SLC_TYPE(1.0);
    for (int k = 1; k <= n-1; k++) {
        k_term *= -y / (SLC_TYPE(k) * SLC_TYPE(n - k));
        sum1   += k_term;
    }
    slc_type term1 = SLC_TYPE(0.5) * exp(ln_pre1) * sum1;

    /* term2: non-alternating digamma series (yk *= +y, not -y) */
    slc_type pre2  = SLC_TYPE(0.5) * exp(SLC_TYPE(n) * ln_x_2);
    slc_type term2 = SLC_TYPE(0.0);
    if (FABS(pre2) > SLC_TYPE(0.0)) {
        /* ψ(n) for integer n = -γ + H_{n-1} */
        slc_type psi_n = -SLC_TYPE(M_EULER);
        for (int k = 1; k <= n-1; k++)
            psi_n += SLC_TYPE(1.0) / SLC_TYPE(k);

        /* npk_fact starts as n!, then iterated as (n+k)! */
        slc_type npk_fact = SLC_TYPE(1.0);
        for (int k = 1; k <= n; k++)
            npk_fact *= SLC_TYPE(k);

        slc_type psi_kp1   = -SLC_TYPE(M_EULER);
        slc_type psi_npkp1 = psi_n + SLC_TYPE(1.0) / SLC_TYPE(n);
        slc_type k_fact    = SLC_TYPE(1.0);
        slc_type yk        = SLC_TYPE(1.0);

        slc_type sum2 = (psi_kp1 + psi_npkp1 - SLC_TYPE(2.0)*ln_x_2) / npk_fact;
        for (int k = 1; k < 20; k++) {
            psi_kp1   += SLC_TYPE(1.0) / SLC_TYPE(k);
            psi_npkp1 += SLC_TYPE(1.0) / SLC_TYPE(n + k);
            k_fact    *= SLC_TYPE(k);
            npk_fact  *= SLC_TYPE(n + k);
            yk        *= y;
            sum2      += yk * (psi_kp1 + psi_npkp1 - SLC_TYPE(2.0)*ln_x_2)
                             / (k_fact * npk_fact);
        }
        slc_type sign2 = SLC_IS_ODD(n) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);
        term2 = sign2 * pre2 * sum2;
    }

    slc_type ex  = exp(x);
    slc_type val = ex * (term1 + term2);
    slc_type err = ex * eps_mach * (FABS(ln_pre1) * FABS(term1) + FABS(term2))
                 + SLC_TYPE(2.0) * eps_mach * FABS(val);
    return SLC_RESULT(val, err);
}

/* Small-x series for the spherical Bessel function yₗ(x); A&S 10.1.3.
 * GSL reference: bessel_yl_small_x (bessel_y.c). lmax=200, converges for x < 3.
 *
 * yₗ(x) = -(2l-1)!! / x^{l+1}  *  Σ_{i=0}^{lmax} t^i / t_coeff_i
 * where  t = -x²/2  and  t_coeff_i = Π_{j=1}^{i} j*(2(j-l)-1)
 *
 * (2l-1)!! = 1·3·5·…·(2l-1); (-1)!! ≡ 1 for l=0. */
DEVICE_FUNC slc_result slc_bessel_yl_small_x(int l, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    slc_type den = slc_sf_pow_int(x, l + 1);
    if (FABS(den) == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

    /* (2l-1)!! computed iteratively; loop is vacuous for l=0, giving (-1)!!=1 */
    slc_type num_fact = SLC_TYPE(1.0);
    for (int j = 1; j <= l; j++)
        num_fact *= SLC_TYPE(2*j - 1);

    slc_type t       = SLC_TYPE(-0.5) * x * x;
    slc_type sum     = SLC_TYPE(1.0);
    slc_type t_coeff = SLC_TYPE(1.0);
    slc_type t_power = SLC_TYPE(1.0);
    for (int i = 1; i <= 200; i++) {
        t_coeff /= SLC_TYPE(i) * SLC_TYPE(2*(i - l) - 1);
        t_power *= t;
        slc_type delta = t_power * t_coeff;
        sum += delta;
        if (FABS(delta / sum) < SLC_TYPE(0.5) * eps_mach) break;
    }

    slc_type val = -num_fact / den * sum;
    slc_type err = eps_mach * FABS(val);
    return SLC_RESULT(val, err);
}

/* Small-x scaled series for kₗ(x); A&S 10.2.4 + 10.2.6.
 * GSL reference: bessel_kl_scaled_small_x (bessel_k.c). lmax=50.
 *
 * ineg_term = sgn * (2l-1)!! / x^{l+1}  *  Σ_{i=0}^{lmax} t^i / t_coeff_i
 * where  t = +x²/2  (positive, unlike yl_small_x which uses -x²/2)
 * and    t_coeff_i = Π_{j=1}^{i} j*(2(j-l)-1)   (same recurrence as yl)
 * sgn = (-1)^l
 *
 * val = exp(x) * (-sgn * π/2) * (exp(x)*il_scaled(l,x) - ineg_term) */
DEVICE_FUNC slc_result slc_bessel_kl_scaled_small_x(int l, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif

    slc_type den = slc_sf_pow_int(x, l + 1);
    if (FABS(den) == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

    /* (2l-1)!! — vacuous loop for l=0 gives (-1)!!=1 */
    slc_type num_fact = SLC_TYPE(1.0);
    for (int j = 1; j <= l; j++)
        num_fact *= SLC_TYPE(2*j - 1);

    /* t = +x²/2 (non-alternating, differs from yl which uses -x²/2) */
    slc_type t       = SLC_TYPE(0.5) * x * x;
    slc_type sum     = SLC_TYPE(1.0);
    slc_type t_coeff = SLC_TYPE(1.0);
    slc_type t_power = SLC_TYPE(1.0);
    for (int i = 1; i < 50; i++) {
        t_coeff /= SLC_TYPE(i) * SLC_TYPE(2*(i - l) - 1);
        t_power *= t;
        slc_type delta = t_power * t_coeff;
        sum += delta;
        if (FABS(delta / sum) < eps_mach) break;
    }

    slc_type sgn       = SLC_IS_ODD(l) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);
    slc_type ex        = exp(x);
    slc_type il_scaled = slc_sf_bessel_il_scaled(l, x);
    slc_type ineg_term = sgn * num_fact / den * sum;
    slc_type val = ex * (-sgn * SLC_TYPE(0.5) * SLC_TYPE(M_PI)) * (ex * il_scaled - ineg_term);
    slc_type err = SLC_TYPE(2.0) * eps_mach * FABS(val);
    return SLC_RESULT(val, err);
}

/* Spherical modified Bessel base cases (lowercase i/k = spherical) */

/* Scaled spherical modified Bessel i₀(x) = e^{-|x|}·sinh(|x|)/|x|.
 * GSL reference: gsl_sf_bessel_i0_scaled_e (bessel_i.c).
 *
 *  |x| = 0            : 1
 *  |x| < 0.2          : e^{-|x|} * Σ_{k=0}^{5} |x|^{2k} / (2k+1)!
 *  0.2 ≤ |x| < thresh : (1 - e^{-2|x|}) / (2|x|)   exact form
 *  |x| ≥ thresh       : 1 / (2|x|)                  e^{-2|x|} < eps */
DEVICE_FUNC slc_result slc_bessel_i0_scaled(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    slc_type ax = FABS(x);
    slc_type val;

    if (ax == SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    } else if (ax < SLC_TYPE(0.2)) {
        slc_type eax = exp(-ax);
        slc_type y   = ax * ax;
        /* sinh(ax)/ax = Σ (ax)^{2k}/(2k+1)! = Σ y^k / (2k+1)! */
        slc_type sum = SLC_TYPE(1.0) + y*(SLC_TYPE(1.0/6.0)
                     + y*(SLC_TYPE(1.0/120.0)
                     + y*(SLC_TYPE(1.0/5040.0)
                     + y*(SLC_TYPE(1.0/362880.0)
                     + y* SLC_TYPE(1.0/39916800.0)))));
        val = eax * sum;
    } else if (ax < SLC_TYPE(-0.5) * log(eps_mach)) {
        /* exact: e^{-|x|}·sinh(|x|)/|x| = (1 - e^{-2|x|})/(2|x|) */
        val = (SLC_TYPE(1.0) - exp(SLC_TYPE(-2.0)*ax)) / (SLC_TYPE(2.0)*ax);
    } else {
        /* e^{-2|x|} < eps: drop it */
        val = SLC_TYPE(1.0) / (SLC_TYPE(2.0)*ax);
    }
    return SLC_RESULT(val, SLC_TYPE(2.0) * eps_mach * FABS(val));
}

/* Scaled spherical modified Bessel i₁(x) = e^{-|x|}·(cosh(x)/x - sinh(x)/x²); odd in x.
 * GSL reference: gsl_sf_bessel_i1_scaled_e (bessel_i.c).
 *
 *  x = 0            : 0
 *  |x| < 3·MIN      : 0  (underflow)
 *  |x| < 0.25       : e^{-|x|}·(x/3)·Σ_{k=0}^{5} (x²)^k / c_k
 *  |x| ≥ 0.25       : 0.5·(|x|(1+e^{-2|x|}) - (1-e^{-2|x|})) / |x|²,  negated for x<0 */
DEVICE_FUNC slc_result slc_bessel_i1_scaled(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    slc_type ax = FABS(x);
    slc_type val;

    if (x == SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    } else if (ax < SLC_TYPE(3.0) * SLC_TYPE(SLC_MIN)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    } else if (ax < SLC_TYPE(0.25)) {
        slc_type eax = exp(-ax);
        slc_type y   = x * x;
        slc_type sum = SLC_TYPE(1.0) + y*(SLC_TYPE(1.0/10.0)
                     + y*(SLC_TYPE(1.0/280.0)
                     + y*(SLC_TYPE(1.0/15120.0)
                     + y*(SLC_TYPE(1.0/1330560.0)
                     + y* SLC_TYPE(1.0/172972800.0)))));
        val = eax * x / SLC_TYPE(3.0) * sum;
    } else {
        slc_type ex = exp(SLC_TYPE(-2.0) * ax);
        val = SLC_TYPE(0.5) * (ax*(SLC_TYPE(1.0)+ex) - (SLC_TYPE(1.0)-ex)) / (ax*ax);
        if (x < SLC_TYPE(0.0)) val = -val;
    }
    return SLC_RESULT(val, SLC_TYPE(2.0) * eps_mach * FABS(val));
}

/* Scaled spherical modified Bessel i₂(x); even in x (i₂(−x) = i₂(x)).
 * GSL reference: gsl_sf_bessel_i2_scaled_e (bessel_i.c).
 *
 *  x = 0            : 0
 *  |x| < 4·√MIN     : 0  (underflow)
 *  |x| < 0.25       : e^{-|x|}·(x²/15)·Σ_{k=0}^{5} (x²)^k / c_k
 *  |x| ≥ 0.25       : 0.5·((3+x²)(1−e^{-2|x|}) − 3|x|(1+e^{-2|x|})) / |x|³ */
DEVICE_FUNC slc_result slc_bessel_i2_scaled(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    slc_type ax = FABS(x);
    slc_type val;

    if (x == SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    } else if (ax < SLC_TYPE(4.0) * SLC_TYPE(SLC_SQRT_MIN)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    } else if (ax < SLC_TYPE(0.25)) {
        slc_type y   = x * x;
        slc_type sum = SLC_TYPE(1.0) + y*(SLC_TYPE(1.0/14.0)
                     + y*(SLC_TYPE(1.0/504.0)
                     + y*(SLC_TYPE(1.0/33264.0)
                     + y*(SLC_TYPE(1.0/3459456.0)
                     + y* SLC_TYPE(1.0/518918400.0)))));
        val = exp(-ax) * y / SLC_TYPE(15.0) * sum;
    } else {
        slc_type ex = exp(SLC_TYPE(-2.0) * ax);
        slc_type x2 = x * x;
        val = SLC_TYPE(0.5) * ((SLC_TYPE(3.0)+x2)*(SLC_TYPE(1.0)-ex)
                             - SLC_TYPE(3.0)*ax*(SLC_TYPE(1.0)+ex))
                           / (ax*ax*ax);
    }
    return SLC_RESULT(val, SLC_TYPE(2.0) * eps_mach * FABS(val));
}

/* Scaled spherical modified Bessel k₀(x) = e^x·k₀(x) = π/(2x).
 * GSL reference: gsl_sf_bessel_k0_scaled_e (bessel_k.c). Closed form — no series needed. */
DEVICE_FUNC slc_result slc_bessel_k0_scaled(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    if (x <= SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    slc_type val = SLC_TYPE(M_PI) / (SLC_TYPE(2.0) * x);
    return SLC_RESULT(val, SLC_TYPE(2.0) * eps_mach * val);
}

/* Scaled spherical modified Bessel k₁(x) = e^x·k₁(x) = π/(2x)·(1 + 1/x).
 * GSL reference: gsl_sf_bessel_k1_scaled_e (bessel_k.c). Closed form — no series needed.
 * Overflow guard at x < (√π+1)/(√2·√MAX) prevents 1/x² from overflowing. */
DEVICE_FUNC slc_result slc_bessel_k1_scaled(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    if (x <= SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    if (x < (SLC_TYPE(M_SQRTPI) + SLC_TYPE(1.0)) / (SLC_TYPE(M_SQRT2) * SLC_TYPE(SLC_SQRT_MAX)))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    slc_type val = SLC_TYPE(M_PI) / (SLC_TYPE(2.0) * x) * (SLC_TYPE(1.0) + SLC_TYPE(1.0)/x);
    return SLC_RESULT(val, SLC_TYPE(2.0) * eps_mach * val);
}

/* Scaled spherical modified Bessel k₂(x) = e^x·k₂(x) = π/(2x)·(1 + 3/x·(1 + 1/x)).
 * GSL reference: gsl_sf_bessel_k2_scaled_e (bessel_k.c). Closed form — no series needed.
 * Overflow guard at x < 2/∛MAX prevents 1/x³ from overflowing. */
DEVICE_FUNC slc_result slc_bessel_k2_scaled(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    if (x <= SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    if (x < SLC_TYPE(2.0) / SLC_TYPE(SLC_ROOT3_MAX))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    slc_type val = SLC_TYPE(M_PI) / (SLC_TYPE(2.0) * x)
                 * (SLC_TYPE(1.0) + SLC_TYPE(3.0)/x * (SLC_TYPE(1.0) + SLC_TYPE(1.0)/x));
    return SLC_RESULT(val, SLC_TYPE(2.0) * eps_mach * val);
}

/* Olver ζ-function inverse */

/* Inverse of the Olver zeta mapping: given -ζ (always ≥ 0), returns z > 1 such that ζ(z) = -(-ζ).
 * Uses three Chebyshev patches matched to GSL's gsl_sf_bessel_Olver_zofmzeta. */
DEVICE_FUNC slc_type slc_bessel_Olver_zofmzeta(slc_type minus_zeta)
{
    if (minus_zeta < SLC_TYPE(1.0)) {
        /* mzeta ∈ [0,1): x = 2*mzeta - 1 ∈ [-1,1) */
        slc_type x = SLC_TYPE(2.0) * minus_zeta - SLC_TYPE(1.0);
        return slc_olver_cheb_zofmzeta_a(x);
    } else if (minus_zeta < SLC_TYPE(10.0)) {
        /* mzeta ∈ [1,10): x = (2*mzeta - 11)/9 ∈ [-1,1) */
        slc_type x = (SLC_TYPE(2.0) * minus_zeta - SLC_TYPE(11.0)) / SLC_TYPE(9.0);
        return slc_olver_cheb_zofmzeta_b(x);
    } else {
        /* mzeta ∈ [10,∞): x = 2*(10/mzeta)^(3/2) - 1; result scaled by mzeta^(3/2) */
        slc_type mz32 = pow(minus_zeta, SLC_TYPE(1.5));
        slc_type x    = SLC_TYPE(2.0) * pow(SLC_TYPE(10.0) / minus_zeta, SLC_TYPE(1.5)) - SLC_TYPE(1.0);
        return slc_olver_cheb_zofmzeta_c(x) * mz32;
    }
}

/* =========================================================================
 * Integer-order cylindrical Bessel functions — section 3c
 * ========================================================================= */

/* Integer-order cylindrical Jₙ(x).
 * GSL reference: gsl_sf_bessel_Jn_e (bessel_Jn.c).
 *
 * Symmetries applied first: J_{-n}(x)=(-1)^n Jₙ(x),  Jₙ(-x)=(-1)^n Jₙ(x).
 * Five dispatch paths for n≥2:
 *   small x    → IJ_taylor(n, x, -1, 50)
 *   large x    → Jnu_asympx  (ROOT4_ε·x > n²+1  or  x>1000 with n≤50)
 *   large n    → Jnu_asymp_Olver  (n>50)
 *   general    → backward recurrence seeded by CF1, normalised via J0 or J1 */
DEVICE_FUNC slc_result slc_sf_bessel_Jn_r(bool compute_err, int n, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    int sign = 1;

    /* J_{-n}(x) = (-1)^n Jₙ(x) */
    if (n < 0) {
        n = -n;
        if (SLC_IS_ODD(n)) sign = -sign;
    }

    /* Jₙ(-x) = (-1)^n Jₙ(x) */
    if (x < SLC_TYPE(0.0)) {
        x = -x;
        if (SLC_IS_ODD(n)) sign = -sign;
    }

    if (n == 0) {
        slc_type v = slc_sf_bessel_J0(x);
        return SLC_RESULT(SLC_TYPE(sign) * v, eps_mach * FABS(v));
    } else if (n == 1) {
        slc_type v = slc_sf_bessel_J1(x);
        return SLC_RESULT(SLC_TYPE(sign) * v, eps_mach * FABS(v));
    }

    /* n >= 2 */
    if (x == SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    } else if (x*x < SLC_TYPE(10.0) * SLC_TYPE(n+1) * SLC_TYPE(SLC_ROOT5_EPSILON)) {
        slc_result b = slc_bessel_IJ_taylor(SLC_TYPE(n), x, -1, 50);
        slc_type val = SLC_TYPE(sign) * b.x;
        return SLC_RESULT(val, b.y + eps_mach * FABS(val));
    } else if (SLC_TYPE(SLC_ROOT4_EPSILON) * x > SLC_TYPE(n*n + 1)) {
        slc_result b = slc_bessel_Jnu_asympx(SLC_TYPE(n), x);
        return SLC_RESULT(SLC_TYPE(sign) * b.x, b.y);
    } else if (n > 50) {
        slc_result b = slc_bessel_Jnu_asymp_Olver(SLC_TYPE(n), x);
        return SLC_RESULT(SLC_TYPE(sign) * b.x, b.y);
    } else if (x > SLC_TYPE(1000.0)) {
        /* Avoid feeding large x to CF1 (n <= 50 here due to branch above) */
        slc_result b = slc_bessel_Jnu_asympx(SLC_TYPE(n), x);
        return SLC_RESULT(SLC_TYPE(sign) * b.x, b.y);
    } else {
        /* Backward recurrence seeded by CF1 ratio, normalised by J0 or J1 */
        slc_result cf1 = slc_bessel_J_CF1(SLC_TYPE(n), x);
        slc_type Jkp1 = SLC_TYPE(SLC_SQRT_MIN) * cf1.x;
        slc_type Jk   = SLC_TYPE(SLC_SQRT_MIN);
        slc_type Jkm1;
        for (int k = n; k > 0; k--) {
            Jkm1 = SLC_TYPE(2.0) * SLC_TYPE(k) / x * Jk - Jkp1;
            Jkp1 = Jk;
            Jk   = Jkm1;
        }
        slc_type ans;
        if (FABS(Jkp1) > FABS(Jk)) {
            ans = slc_sf_bessel_J1(x) / Jkp1 * SLC_TYPE(SLC_SQRT_MIN);
        } else {
            ans = slc_sf_bessel_J0(x) / Jk   * SLC_TYPE(SLC_SQRT_MIN);
        }
        return SLC_RESULT(SLC_TYPE(sign) * ans, eps_mach * FABS(ans));
    }
}
DEVICE_FUNC slc_type slc_sf_bessel_Jn(int n, slc_type x) { return slc_sf_bessel_Jn_r(false, n, x).x; }

/* Integer-order cylindrical Yₙ(x); x must be > 0 for n≥2.
 * GSL reference: gsl_sf_bessel_Yn_e (bessel_Yn.c).
 *
 * Symmetry: Y_{-n}(x) = (-1)^n Yₙ(x).
 * Four dispatch paths for n≥2, x>0:
 *   x < 5          → Yn_small_x series
 *   ∛ε·x > n²+1   → Ynu_asympx
 *   n > 50         → Ynu_asymp_Olver
 *   general        → forward recurrence from Y0, Y1 (stable for Y, unlike J) */
DEVICE_FUNC slc_result slc_sf_bessel_Yn_r(bool compute_err, int n, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    int sign = 1;

    /* Y_{-n}(x) = (-1)^n Yₙ(x) */
    if (n < 0) {
        n = -n;
        if (SLC_IS_ODD(n)) sign = -1;
    }

    if (n == 0) {
        slc_type v = slc_sf_bessel_Y0(x);
        return SLC_RESULT(SLC_TYPE(sign) * v, eps_mach * FABS(v));
    } else if (n == 1) {
        slc_type v = slc_sf_bessel_Y1(x);
        return SLC_RESULT(SLC_TYPE(sign) * v, eps_mach * FABS(v));
    }

    /* n >= 2 */
    if (x <= SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(5.0)) {
        slc_result b = slc_bessel_Yn_small_x(n, x);
        return SLC_RESULT(SLC_TYPE(sign) * b.x, b.y);
    } else if (SLC_TYPE(SLC_ROOT3_EPSILON) * x > SLC_TYPE(n*n + 1)) {
        slc_result b = slc_bessel_Ynu_asympx(SLC_TYPE(n), x);
        return SLC_RESULT(SLC_TYPE(sign) * b.x, b.y);
    } else if (n > 50) {
        slc_result b = slc_bessel_Ynu_asymp_Olver(SLC_TYPE(n), x);
        return SLC_RESULT(SLC_TYPE(sign) * b.x, b.y);
    } else {
        /* Forward recurrence from Y0, Y1: stable for Y (grows with n) */
        slc_type two_over_x = SLC_TYPE(2.0) / x;
        slc_type bym = slc_sf_bessel_Y0(x);
        slc_type by  = slc_sf_bessel_Y1(x);
        slc_type byp;
        for (int j = 1; j < n; j++) {
            byp = SLC_TYPE(j) * two_over_x * by - bym;
            bym = by;
            by  = byp;
        }
        slc_type val = SLC_TYPE(sign) * by;
        /* Y0/Y1 have no _r variant; use eps_mach as each relative error */
        slc_type err = FABS(val) * SLC_TYPE(2.0) * eps_mach
                     + SLC_TYPE(2.0) * eps_mach * FABS(val);
        return SLC_RESULT(val, err);
    }
}
DEVICE_FUNC slc_type slc_sf_bessel_Yn(int n, slc_type x) { return slc_sf_bessel_Yn_r(false, n, x).x; }

/* Integer-order modified cylindrical Iₙ(x); I(-n,x) = I(n,x), I(n,-x) = (-1)^n I(n,x).
 * GSL reference: gsl_sf_bessel_In_e / gsl_sf_bessel_In_scaled_e (bessel_In.c).
 *
 * Internally computes scaled = e^{-|x|}·Iₙ(|x|) via five dispatch paths, then
 * multiplies by exp(|x|) to yield the unscaled result.
 *
 * Five scaled dispatch paths (n≥2, x>0):
 *   x² < 10·(n+1)/e       → IJ_taylor(n, x, +1, 50)·e^{-x}
 *   n<150 && x<1e7         → CF1 backward recurrence, normalised by I0_scaled
 *   min(0.29/n², 0.5/(n²+x²)) < 0.5·∛ε  → Inu_scaled_asymp_unif
 *   else                   → recur from nhi=2+⌊1.2/⁶√ε⌋ using asymp_unif seeds */
DEVICE_FUNC slc_result slc_sf_bessel_In_r(bool compute_err, int n, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
    const slc_type LOG_MAX  = SLC_TYPE(708.0);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
    const slc_type LOG_MAX  = SLC_TYPE(87.0);
#endif
    int na  = (n < 0) ? -n : n;      /* I(-n,z) = I(n,z) */
    slc_type ax = FABS(x);

    /* ── Compute scaled_val = e^{-ax}·Iₙ(ax) ── */
    slc_type scaled_val, scaled_err;

    if (na == 0) {
        scaled_val = slc_sf_bessel_I0_scaled(ax);
        scaled_err = eps_mach * scaled_val;
    } else if (na == 1) {
        scaled_val = slc_sf_bessel_I1_scaled(ax);
        scaled_err = eps_mach * FABS(scaled_val);
    } else if (ax == SLC_TYPE(0.0)) {
        scaled_val = SLC_TYPE(0.0);
        scaled_err = SLC_TYPE(0.0);
    } else if (ax*ax < SLC_TYPE(10.0) * SLC_TYPE(na+1) / SLC_TYPE(M_E)) {
        slc_result t  = slc_bessel_IJ_taylor(SLC_TYPE(na), ax, 1, 50);
        slc_type   ex = exp(-ax);
        scaled_val = t.x * ex;
        scaled_err = t.y * ex + SLC_TYPE(2.0) * eps_mach * FABS(scaled_val);
    } else if (na < 150 && ax < SLC_TYPE(1.0e7)) {
        /* Backward recurrence seeded by CF1 ratio, normalised by I0_scaled */
        slc_type I0s = slc_sf_bessel_I0_scaled(ax);
        slc_type rat = slc_bessel_I_CF1_ser(SLC_TYPE(na), ax);
        slc_type Ikp1 = SLC_TYPE(SLC_SQRT_MIN) * rat;
        slc_type Ik   = SLC_TYPE(SLC_SQRT_MIN);
        slc_type Ikm1;
        for (int k = na; k >= 1; k--) {
            Ikm1 = Ikp1 + SLC_TYPE(2.0) * SLC_TYPE(k) / ax * Ik;
            Ikp1 = Ik;
            Ik   = Ikm1;
        }
        scaled_val = I0s * SLC_TYPE(SLC_SQRT_MIN) / Ik;
        scaled_err = SLC_TYPE(2.0) * eps_mach * FABS(scaled_val);
    } else {
        slc_type term1    = SLC_TYPE(0.29) / SLC_TYPE(na*na);
        slc_type term2    = SLC_TYPE(0.5)  / (SLC_TYPE(na*na) + ax*ax);
        slc_type min_term = min(term1, term2);
        if (min_term < SLC_TYPE(0.5) * SLC_TYPE(SLC_ROOT3_EPSILON)) {
            slc_result asym = slc_bessel_Inu_scaled_asymp_unif(SLC_TYPE(na), ax);
            scaled_val = asym.x;
            scaled_err = asym.y;
        } else {
            /* Recur from nhi down to na using asymp_unif seeds */
            int nhi = 2 + int(SLC_TYPE(1.2) / SLC_TYPE(SLC_ROOT6_EPSILON));
            slc_result r_hi1 = slc_bessel_Inu_scaled_asymp_unif(SLC_TYPE(nhi+1), ax);
            slc_result r_hi  = slc_bessel_Inu_scaled_asymp_unif(SLC_TYPE(nhi),   ax);
            slc_type Ikp1 = r_hi1.x;
            slc_type Ik   = r_hi.x;
            slc_type Ikm1;
            for (int k = nhi; k > na; k--) {
                Ikm1 = Ikp1 + SLC_TYPE(2.0) * SLC_TYPE(k) / ax * Ik;
                Ikp1 = Ik;
                Ik   = Ikm1;
            }
            scaled_val = Ik;
            scaled_err = Ik * (r_hi1.y / r_hi1.x + r_hi.y / r_hi.x);
        }
    }

    /* ── Unscale: val = exp(ax) · scaled_val ── */
    if (ax > LOG_MAX)
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

    slc_type ex  = exp(ax);
    slc_type val = ex * scaled_val;
    slc_type err = ex * scaled_err + ax * eps_mach * FABS(val);

    /* I(n,-x) = (-1)^n I(n,x) */
    if (x < SLC_TYPE(0.0) && SLC_IS_ODD(na)) val = -val;

    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_bessel_In(int n, slc_type x) { return slc_sf_bessel_In_r(false, n, x).x; }

/* Integer-order modified cylindrical Kₙ(x); K(-n,x) = K(n,x), x > 0.
 * GSL reference: gsl_sf_bessel_Kn_e / gsl_sf_bessel_Kn_scaled_e (bessel_Kn.c).
 *
 * Internally computes scaled = e^x·Kₙ(x) via five dispatch paths, then
 * multiplies by exp(-x) to yield the unscaled result.
 *
 * Five scaled dispatch paths (n≥2, x>0):
 *   x ≤ 5                              → Kn_scaled_small_x series
 *   ∛ε·x > 0.25·(n²+1)                → Knu_scaled_asympx
 *   min(0.29/n², 0.5/(n²+x²)) < ∛ε   → Knu_scaled_asymp_unif
 *   else                               → upward recurrence from K0_scaled, K1_scaled */
DEVICE_FUNC slc_result slc_sf_bessel_Kn_r(bool compute_err, int n, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    int na = (n < 0) ? -n : n;         /* K(-n,z) = K(n,z) */

    if (x <= SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

    /* ── Compute scaled_val = e^x·Kₙ(x) ── */
    slc_type scaled_val, scaled_err;

    if (na == 0) {
        scaled_val = slc_sf_bessel_K0_scaled(x);
        scaled_err = eps_mach * scaled_val;
    } else if (na == 1) {
        scaled_val = slc_sf_bessel_K1_scaled(x);
        scaled_err = eps_mach * scaled_val;
    } else if (x <= SLC_TYPE(5.0)) {
        slc_result b = slc_bessel_Kn_scaled_small_x(na, x);
        scaled_val = b.x;
        scaled_err = b.y;
    } else if (SLC_TYPE(SLC_ROOT3_EPSILON) * x > SLC_TYPE(0.25) * SLC_TYPE(na*na + 1)) {
        slc_result b = slc_bessel_Knu_scaled_asympx(SLC_TYPE(na), x);
        scaled_val = b.x;
        scaled_err = b.y;
    } else if (min(SLC_TYPE(0.29) / SLC_TYPE(na*na),
                   SLC_TYPE(0.5)  / (SLC_TYPE(na*na) + x*x))
               < SLC_TYPE(SLC_ROOT3_EPSILON)) {
        slc_result b = slc_bessel_Knu_scaled_asymp_unif(SLC_TYPE(na), x);
        scaled_val = b.x;
        scaled_err = b.y;
    } else {
        /* Upward recurrence from K0_scaled, K1_scaled; stable since K grows with n */
        slc_type two_over_x = SLC_TYPE(2.0) / x;
        slc_type K0s = slc_sf_bessel_K0_scaled(x);
        slc_type K1s = slc_sf_bessel_K1_scaled(x);
        slc_type bjm1 = K0s;
        slc_type bj   = K1s;
        slc_type bjp1;
        for (int j = 1; j < na; j++) {
            bjp1 = bjm1 + SLC_TYPE(j) * two_over_x * bj;
            bjm1 = bj;
            bj   = bjp1;
        }
        scaled_val = bj;
        /* K0/K1 have no _r variant; use eps_mach as each relative error */
        scaled_err = SLC_TYPE(na) * FABS(bj) * SLC_TYPE(2.0) * eps_mach
                   + SLC_TYPE(2.0) * eps_mach * FABS(bj);
    }

    /* ── Unscale: val = exp(-x) · scaled_val ── */
    slc_type ex  = exp(-x);
    slc_type val = ex * scaled_val;
    slc_type err = ex * scaled_err + x * eps_mach * FABS(val);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_bessel_Kn(int n, slc_type x) { return slc_sf_bessel_Kn_r(false, n, x).x; }

/* Scaled e^{-|x|}·Iₙ(x); I_scaled(-n,x)=I_scaled(n,x), I_scaled(n,-x)=(-1)^n·I_scaled(n,|x|).
 * GSL reference: gsl_sf_bessel_In_scaled_e (bessel_In.c).
 * Same five dispatch paths as slc_sf_bessel_In_r without the final exp(|x|) unscaling step. */
DEVICE_FUNC slc_result slc_sf_bessel_In_scaled_r(bool compute_err, int n, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    int na  = (n < 0) ? -n : n;
    slc_type ax = FABS(x);

    slc_type val, err;

    if (na == 0) {
        val = slc_sf_bessel_I0_scaled(ax);
        err = eps_mach * val;
    } else if (na == 1) {
        val = slc_sf_bessel_I1_scaled(ax);
        err = eps_mach * FABS(val);
    } else if (ax == SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    } else if (ax*ax < SLC_TYPE(10.0) * SLC_TYPE(na+1) / SLC_TYPE(M_E)) {
        slc_result t  = slc_bessel_IJ_taylor(SLC_TYPE(na), ax, 1, 50);
        slc_type   ex = exp(-ax);
        val = t.x * ex;
        err = t.y * ex + SLC_TYPE(2.0) * eps_mach * FABS(val);
    } else if (na < 150 && ax < SLC_TYPE(1.0e7)) {
        slc_type I0s = slc_sf_bessel_I0_scaled(ax);
        slc_type rat = slc_bessel_I_CF1_ser(SLC_TYPE(na), ax);
        slc_type Ikp1 = SLC_TYPE(SLC_SQRT_MIN) * rat;
        slc_type Ik   = SLC_TYPE(SLC_SQRT_MIN);
        slc_type Ikm1;
        for (int k = na; k >= 1; k--) {
            Ikm1 = Ikp1 + SLC_TYPE(2.0) * SLC_TYPE(k) / ax * Ik;
            Ikp1 = Ik;
            Ik   = Ikm1;
        }
        val = I0s * SLC_TYPE(SLC_SQRT_MIN) / Ik;
        err = SLC_TYPE(2.0) * eps_mach * FABS(val);
    } else {
        slc_type term1    = SLC_TYPE(0.29) / SLC_TYPE(na*na);
        slc_type term2    = SLC_TYPE(0.5)  / (SLC_TYPE(na*na) + ax*ax);
        if (min(term1, term2) < SLC_TYPE(0.5) * SLC_TYPE(SLC_ROOT3_EPSILON)) {
            slc_result asym = slc_bessel_Inu_scaled_asymp_unif(SLC_TYPE(na), ax);
            val = asym.x;
            err = asym.y;
        } else {
            int nhi = 2 + int(SLC_TYPE(1.2) / SLC_TYPE(SLC_ROOT6_EPSILON));
            slc_result r_hi1 = slc_bessel_Inu_scaled_asymp_unif(SLC_TYPE(nhi+1), ax);
            slc_result r_hi  = slc_bessel_Inu_scaled_asymp_unif(SLC_TYPE(nhi),   ax);
            slc_type Ikp1 = r_hi1.x;
            slc_type Ik   = r_hi.x;
            slc_type Ikm1;
            for (int k = nhi; k > na; k--) {
                Ikm1 = Ikp1 + SLC_TYPE(2.0) * SLC_TYPE(k) / ax * Ik;
                Ikp1 = Ik;
                Ik   = Ikm1;
            }
            val = Ik;
            err = Ik * (r_hi1.y / r_hi1.x + r_hi.y / r_hi.x);
        }
    }

    /* I_scaled(n,-x) = (-1)^n · I_scaled(n,|x|) */
    if (x < SLC_TYPE(0.0) && SLC_IS_ODD(na)) val = -val;
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_bessel_In_scaled(int n, slc_type x) { return slc_sf_bessel_In_scaled_r(false, n, x).x; }

/* =========================================================================
 * Integer-order spherical Bessel functions — section 3c
 * ========================================================================= */

/* Spherical Bessel jₗ(x) = √(π/(2x))·J_{l+1/2}(x); l ≥ 0, x ≥ 0.
 * GSL reference: gsl_sf_bessel_jl_e (bessel_j.c).
 *
 * Base cases l=0,1,2 are closed-form; l≥3 uses six dispatch paths:
 *   x² < 10·(l+½)/e           → IJ_taylor(l+½, x, -1, 50) × √(π/2x)
 *   ⁴√ε·x > l²+l+1            → Jnu_asympx(l+½, x) × √(π/2x)
 *   l > 1/⁶√ε                  → Jnu_asymp_Olver(l+½, x) × √(π/2x)
 *   x > 1000 && x > l²         → Jnu_asympx (avoid CF1 at large x)
 *   else                        → backward recurrence from J_CF1, normalised by j0 or j1 */
DEVICE_FUNC slc_result slc_sf_bessel_jl_r(bool compute_err, int l, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    if (l < 0 || x < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    if (x == SLC_TYPE(0.0))
        return SLC_RESULT(l > 0 ? SLC_TYPE(0.0) : SLC_TYPE(1.0), SLC_TYPE(0.0));

    /* ── Base cases ── */
    if (l == 0) {
        slc_type v = slc_sf_bessel_j0(x);
        return SLC_RESULT(v, eps_mach * FABS(v));
    } else if (l == 1) {
        slc_type v = slc_sf_bessel_j1(x);
        slc_type ax = FABS(x);
        slc_type err;
        if (ax < SLC_TYPE(0.25)) {
            err = SLC_TYPE(2.0) * eps_mach * FABS(v);
        } else {
            slc_type sx = sin(x), cx = cos(x);
            err = SLC_TYPE(2.0) * eps_mach * (FABS(sx / (x*x)) + FABS(cx / x))
                + SLC_TYPE(2.0) * eps_mach * FABS(v);
        }
        return SLC_RESULT(v, err);
    } else if (l == 2) {
        slc_type ax = FABS(x);
        slc_type val, err;
        if (ax < SLC_TYPE(4.0) * SLC_TYPE(SLC_SQRT_MIN)) {
            return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
        } else if (ax < SLC_TYPE(1.3)) {
            slc_type y   = x * x;
            slc_type sum = SLC_TYPE(1.0) + y*(SLC_TYPE(-1.0/14.0)
                         + y*(SLC_TYPE( 1.0/504.0)
                         + y*(SLC_TYPE(-1.0/33264.0)
                         + y*(SLC_TYPE( 1.0/3459456.0)
                         + y*(SLC_TYPE(-1.0/518918400.0)
                         + y*(SLC_TYPE( 1.0/105859353600.0)
                         + y*(SLC_TYPE(-1.0/28158588057600.0)
                         + y*(SLC_TYPE( 1.0/9461285587353600.0)
                         + y* SLC_TYPE(-1.0/3916972233164390400.0)))))))));
            val = y / SLC_TYPE(15.0) * sum;
        } else {
            slc_type sx = sin(x), cx = cos(x);
            slc_type f  = SLC_TYPE(3.0) / (x*x) - SLC_TYPE(1.0);
            val = (f * sx - SLC_TYPE(3.0) * cx / x) / x;
            err = SLC_TYPE(2.0) * eps_mach * (FABS(f * sx / x) + SLC_TYPE(3.0) * FABS(cx / (x*x)))
                + SLC_TYPE(2.0) * eps_mach * FABS(val);
            return SLC_RESULT(val, err);
        }
        return SLC_RESULT(val, SLC_TYPE(2.0) * eps_mach * FABS(val));
    }

    /* ── l ≥ 3: common pre-factor √(π/(2x)) for asymptotic / Taylor paths ── */
    slc_type pre = sqrt(SLC_TYPE(0.5) * SLC_TYPE(M_PI) / x);
    slc_type lh  = SLC_TYPE(l) + SLC_TYPE(0.5);     /* ν = l + 1/2 */

    if (x*x < SLC_TYPE(10.0) * (SLC_TYPE(l) + SLC_TYPE(0.5)) / SLC_TYPE(M_E)) {
        slc_result b  = slc_bessel_IJ_taylor(lh, x, -1, 50);
        slc_type   v  = pre * b.x;
        return SLC_RESULT(v, pre * b.y + SLC_TYPE(2.0) * eps_mach * FABS(v));
    } else if (SLC_TYPE(SLC_ROOT4_EPSILON) * x > SLC_TYPE(l*l + l + 1)) {
        slc_result b = slc_bessel_Jnu_asympx(lh, x);
        slc_type   v = pre * b.x;
        return SLC_RESULT(v, SLC_TYPE(2.0) * eps_mach * FABS(v) + pre * b.y);
    } else if (SLC_TYPE(l) > SLC_TYPE(1.0) / SLC_TYPE(SLC_ROOT6_EPSILON)) {
        slc_result b = slc_bessel_Jnu_asymp_Olver(lh, x);
        slc_type   v = pre * b.x;
        return SLC_RESULT(v, SLC_TYPE(2.0) * eps_mach * FABS(v) + pre * b.y);
    } else if (x > SLC_TYPE(1000.0) && x > SLC_TYPE(l*l)) {
        slc_result b = slc_bessel_Jnu_asympx(lh, x);
        slc_type   v = pre * b.x;
        return SLC_RESULT(v, SLC_TYPE(2.0) * eps_mach * FABS(v) + pre * b.y);
    } else {
        /* Backward recurrence seeded by CF1, normalised by j0 or j1 */
        const slc_type J_SMALL = SLC_TYPE(SLC_MIN) / eps_mach;
        slc_result cf1   = slc_bessel_J_CF1(lh, x);
        slc_type   jellp1 = J_SMALL * cf1.x;
        slc_type   jell   = J_SMALL;
        slc_type   jellm1;
        for (int ell = l; ell > 0; ell--) {
            jellm1 = -jellp1 + SLC_TYPE(2*ell + 1) / x * jell;
            jellp1 = jell;
            jell   = jellm1;
        }
        slc_type err_scale = SLC_TYPE(4.0) * eps_mach * (SLC_TYPE(0.5)*SLC_TYPE(l) + SLC_TYPE(1.0));
        slc_type val;
        if (FABS(jell) > FABS(jellp1)) {
            slc_type p = J_SMALL / jell;
            val = slc_sf_bessel_j0(x) * p;
        } else {
            slc_type p = J_SMALL / jellp1;
            val = slc_sf_bessel_j1(x) * p;
        }
        return SLC_RESULT(val, err_scale * FABS(val) + eps_mach * FABS(val));
    }
}
DEVICE_FUNC slc_type slc_sf_bessel_jl(int l, slc_type x) { return slc_sf_bessel_jl_r(false, l, x).x; }

/* Spherical Bessel yₗ(x) = √(π/(2x))·Y_{l+1/2}(x); l ≥ 0, x > 0.
 * GSL reference: gsl_sf_bessel_yl_e (bessel_y.c).
 *
 * Base cases l=0,1,2 are closed-form; l≥3 uses four dispatch paths:
 *   x < 3                     → yl_small_x series
 *   ∛ε·x > l²+l+1             → Ynu_asympx(l+½, x) × √(π/2x)
 *   l > 40                    → Ynu_asymp_Olver(l+½, x) × √(π/2x)
 *   else                      → upward recurrence from y0, y1 (stable for y) */
DEVICE_FUNC slc_result slc_sf_bessel_yl_r(bool compute_err, int l, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    if (l < 0 || x <= SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

    /* ── Base cases ── */
    if (l == 0) {
        slc_type v = slc_sf_bessel_y0(x);
        return SLC_RESULT(v, SLC_TYPE(2.0) * eps_mach * FABS(v));
    } else if (l == 1) {
        if (x < SLC_TYPE(1.0) / SLC_TYPE(SLC_SQRT_MAX))
            return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
        slc_type v = slc_sf_bessel_y1(x);
        return SLC_RESULT(v, eps_mach * FABS(v));
    } else if (l == 2) {
        if (x < SLC_TYPE(1.0) / SLC_TYPE(SLC_ROOT3_MAX))
            return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
        slc_type val, err;
        if (x < SLC_TYPE(0.5)) {
            slc_type y   = x * x;
            slc_type sum = SLC_TYPE(1.0) + y*(SLC_TYPE( 1.0/6.0)
                         + y*(SLC_TYPE( 1.0/24.0)
                         + y*(SLC_TYPE(-1.0/144.0)
                         + y*(SLC_TYPE( 1.0/3456.0)
                         + y*(SLC_TYPE(-1.0/172800.0)
                         + y*(SLC_TYPE( 1.0/14515200.0)
                         + y* SLC_TYPE(-1.0/1828915200.0)))))));
            val = SLC_TYPE(-3.0) / (x*x*x) * sum;
        } else {
            slc_type sx = sin(x), cx = cos(x);
            slc_type a  = SLC_TYPE(3.0) / (x*x);
            val = (SLC_TYPE(1.0) - a) / x * cx - a * sx;
            err = eps_mach * (FABS(cx / x) + FABS(sx / (x*x)))
                + eps_mach * FABS(val);
            return SLC_RESULT(val, err);
        }
        return SLC_RESULT(val, eps_mach * FABS(val));
    }

    /* ── l ≥ 3 ── */
    if (x < SLC_TYPE(3.0)) {
        slc_result b = slc_bessel_yl_small_x(l, x);
        return SLC_RESULT(b.x, b.y);
    }

    slc_type pre = sqrt(SLC_TYPE(0.5) * SLC_TYPE(M_PI) / x);
    slc_type lh  = SLC_TYPE(l) + SLC_TYPE(0.5);

    if (SLC_TYPE(SLC_ROOT3_EPSILON) * x > SLC_TYPE(l*l + l + 1)) {
        slc_result b = slc_bessel_Ynu_asympx(lh, x);
        return SLC_RESULT(pre * b.x, pre * b.y);
    } else if (l > 40) {
        slc_result b = slc_bessel_Ynu_asymp_Olver(lh, x);
        return SLC_RESULT(pre * b.x, pre * b.y);
    } else {
        /* Upward recurrence from y0, y1; stable since y grows with l */
        slc_type bym = slc_sf_bessel_y0(x);
        slc_type by  = slc_sf_bessel_y1(x);
        slc_type byp;
        for (int j = 1; j < l; j++) {
            byp = SLC_TYPE(2*j + 1) / x * by - bym;
            bym = by;
            by  = byp;
        }
        /* y0/y1 have no _r variant; use eps_mach as each relative error */
        slc_type err = FABS(by) * (eps_mach + SLC_TYPE(2.0) * eps_mach);
        return SLC_RESULT(by, err);
    }
}
DEVICE_FUNC slc_type slc_sf_bessel_yl(int l, slc_type x) { return slc_sf_bessel_yl_r(false, l, x).x; }

/* Scaled spherical modified Bessel e^{-|x|}·iₗ(x); iₗ(-x) = (-1)^l·iₗ(x).
 * GSL reference: gsl_sf_bessel_il_scaled_e (bessel_i.c).
 *
 * Base cases l=0,1,2 delegate to spherical i0/i1/i2_scaled; l≥3 uses:
 *   x² < 10·(l+1.5)/e       → IJ_taylor(l+½, |x|, +1, 50) × exp(-|x|)·√(π/2|x|)
 *   l < 150                  → il_CF1 backward recurrence, normalised by i0_scaled
 *   min(0.29/(l²+1), 0.5/(l²+1+x²)) < 0.5·∛ε  → asymp_unif × √(π/2|x|)
 *   else                     → recur from LMAX=2+⌊1.2/⁶√ε⌋ using asymp_unif×√(π/2|x|) seeds
 *
 * Recurrence: iₗ₋₁ = iₗ₊₁ + (2l+1)/x·iₗ  (note + sign; stable downward for il). */
DEVICE_FUNC slc_result slc_sf_bessel_il_scaled_r(bool compute_err, int l, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    slc_type sgn = (x < SLC_TYPE(0.0) && SLC_IS_ODD(l)) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);
    slc_type ax  = FABS(x);

    if (l < 0)
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    if (ax == SLC_TYPE(0.0))
        return SLC_RESULT(l == 0 ? SLC_TYPE(1.0) : SLC_TYPE(0.0), SLC_TYPE(0.0));

    if (l == 0) {
        slc_result il = slc_bessel_i0_scaled(ax);
        return SLC_RESULT(sgn * il.x, il.y);
    } else if (l == 1) {
        slc_result il = slc_bessel_i1_scaled(ax);
        return SLC_RESULT(sgn * il.x, il.y);
    } else if (l == 2) {
        slc_result il = slc_bessel_i2_scaled(ax);
        return SLC_RESULT(sgn * il.x, il.y);
    } else if (ax*ax < SLC_TYPE(10.0) * (SLC_TYPE(l) + SLC_TYPE(1.5)) / SLC_TYPE(M_E)) {
        slc_type   lh  = SLC_TYPE(l) + SLC_TYPE(0.5);
        slc_result b   = slc_bessel_IJ_taylor(lh, ax, 1, 50);
        slc_type   pre = exp(-ax) * sqrt(SLC_TYPE(0.5) * SLC_TYPE(M_PI) / ax);
        slc_type   val = sgn * pre * b.x;
        return SLC_RESULT(val, pre * b.y + SLC_TYPE(2.0) * eps_mach * FABS(val));
    } else if (l < 150) {
        /* Backward recurrence seeded by il_CF1 ratio, normalised by i0_scaled */
        slc_result i0s  = slc_bessel_i0_scaled(ax);
        slc_type   rat  = slc_bessel_il_CF1(l, ax);
        slc_type iellp1 = SLC_TYPE(SLC_SQRT_MIN) * rat;
        slc_type iell   = SLC_TYPE(SLC_SQRT_MIN);
        slc_type iellm1;
        for (int ell = l; ell >= 1; ell--) {
            iellm1 = iellp1 + SLC_TYPE(2*ell + 1) / ax * iell;
            iellp1 = iell;
            iell   = iellm1;
        }
        slc_type val = sgn * i0s.x * SLC_TYPE(SLC_SQRT_MIN) / iell;
        slc_type err = i0s.y * SLC_TYPE(SLC_SQRT_MIN) / FABS(iell)
                     + SLC_TYPE(2.0) * eps_mach * FABS(val);
        return SLC_RESULT(val, err);
    } else {
        slc_type lh    = SLC_TYPE(l) + SLC_TYPE(0.5);
        slc_type rt    = sqrt(SLC_TYPE(0.5) * SLC_TYPE(M_PI) / ax);
        slc_type term1 = SLC_TYPE(0.29) / (SLC_TYPE(l*l) + SLC_TYPE(1.0));
        slc_type term2 = SLC_TYPE(0.5)  / (SLC_TYPE(l*l) + SLC_TYPE(1.0) + ax*ax);
        if (min(term1, term2) < SLC_TYPE(0.5) * SLC_TYPE(SLC_ROOT3_EPSILON)) {
            slc_result asym = slc_bessel_Inu_scaled_asymp_unif(lh, ax);
            slc_type   val  = sgn * rt * asym.x;
            return SLC_RESULT(val, rt * asym.y + SLC_TYPE(2.0) * eps_mach * FABS(val));
        } else {
            /* Recur from LMAX down to l using asymp_unif × √(π/2x) seeds */
            int LMAX = 2 + int(SLC_TYPE(1.2) / SLC_TYPE(SLC_ROOT6_EPSILON));
            slc_result r_hi1 = slc_bessel_Inu_scaled_asymp_unif(SLC_TYPE(LMAX+1) + SLC_TYPE(0.5), ax);
            slc_result r_hi  = slc_bessel_Inu_scaled_asymp_unif(SLC_TYPE(LMAX)   + SLC_TYPE(0.5), ax);
            slc_type iellp1 = r_hi1.x * rt;
            slc_type iell   = r_hi.x  * rt;
            slc_type iellm1;
            for (int ell = LMAX; ell >= l+1; ell--) {
                iellm1 = iellp1 + SLC_TYPE(2*ell + 1) / ax * iell;
                iellp1 = iell;
                iell   = iellm1;
            }
            slc_type val = sgn * iellm1;
            slc_type err = FABS(val) * (eps_mach
                         + FABS(r_hi1.y / r_hi1.x) + FABS(r_hi.y / r_hi.x))
                         + SLC_TYPE(2.0) * eps_mach * FABS(val);
            return SLC_RESULT(val, err);
        }
    }
}
DEVICE_FUNC slc_type slc_sf_bessel_il_scaled(int l, slc_type x) { return slc_sf_bessel_il_scaled_r(false, l, x).x; }

/* Scaled spherical modified Bessel e^x·kₗ(x) = √(π/(2x))·e^x·K_{l+1/2}(x); l ≥ 0, x > 0.
 * GSL reference: gsl_sf_bessel_kl_scaled_e (bessel_k.c).
 *
 * Base cases l=0,1,2 delegate to spherical k0/k1/k2_scaled; l≥3 uses:
 *   x < 3                                       → kl_scaled_small_x series
 *   ∛ε·x > l²+l+1                              → Knu_scaled_asympx(l+½, x) × √(π/2x)
 *   min(0.29/(l²+1), 0.5/(l²+1+x²)) < ∛ε      → Knu_scaled_asymp_unif(l+½, x) × √(π/2x)
 *   else                                         → upward recurrence from k0,k1 (stable; K grows with l)
 *
 * Recurrence: kₗ₊₁ = (2l+1)/x·kₗ + kₗ₋₁  (note + sign; contrasts with jₗ's −jₗ₊₁ + ... form). */
DEVICE_FUNC slc_result slc_sf_bessel_kl_scaled_r(bool compute_err, int l, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_EPSILON);
#endif
    if (l < 0 || x <= SLC_TYPE(0.0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));

    /* ── Base cases ── */
    if (l == 0) return slc_bessel_k0_scaled(x);
    if (l == 1) return slc_bessel_k1_scaled(x);
    if (l == 2) return slc_bessel_k2_scaled(x);

    /* ── l ≥ 3 ── */
    if (x < SLC_TYPE(3.0)) {
        return slc_bessel_kl_scaled_small_x(l, x);
    }

    slc_type pre = sqrt(SLC_TYPE(0.5) * SLC_TYPE(M_PI) / x);
    slc_type lh  = SLC_TYPE(l) + SLC_TYPE(0.5);

    if (SLC_TYPE(SLC_ROOT3_EPSILON) * x > SLC_TYPE(l*l + l + 1)) {
        slc_result b = slc_bessel_Knu_scaled_asympx(lh, x);
        return SLC_RESULT(pre * b.x, pre * b.y);
    } else if (min(SLC_TYPE(0.29) / (SLC_TYPE(l*l) + SLC_TYPE(1.0)),
                   SLC_TYPE(0.5)  / (SLC_TYPE(l*l) + SLC_TYPE(1.0) + x*x))
               < SLC_TYPE(SLC_ROOT3_EPSILON)) {
        slc_result b = slc_bessel_Knu_scaled_asymp_unif(lh, x);
        return SLC_RESULT(pre * b.x, pre * b.y);
    } else {
        /* Upward recurrence from k0,k1; stable since kₗ grows with l */
        slc_result r_bkm = slc_bessel_k0_scaled(x);
        slc_result r_bk  = slc_bessel_k1_scaled(x);
        slc_type bkm = r_bkm.x;
        slc_type bk  = r_bk.x;
        slc_type bkp;
        for (int j = 1; j < l; j++) {
            bkp = SLC_TYPE(2*j + 1) / x * bk + bkm;
            bkm = bk;
            bk  = bkp;
        }
        slc_type err = FABS(bk) * (FABS(r_bk.y / r_bk.x) + FABS(r_bkm.y / r_bkm.x))
                     + SLC_TYPE(2.0) * eps_mach * FABS(bk);
        return SLC_RESULT(bk, err);
    }
}
DEVICE_FUNC slc_type slc_sf_bessel_kl_scaled(int l, slc_type x) { return slc_sf_bessel_kl_scaled_r(false, l, x).x; }

/* =========================================================================
 * Bessel function zero for real order ν — section 3c
 * ========================================================================= */

DEVICE_FUNC slc_result slc_sf_bessel_zero_Jnu_r(bool compute_err, slc_type nu, slc_uint_type s)
{
    return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
}
DEVICE_FUNC slc_type slc_sf_bessel_zero_Jnu(slc_type nu, slc_uint_type s) { return slc_sf_bessel_zero_Jnu_r(false, nu, s).x; }

/* -------------------------------------------------------------------------
 * slc_sf_bessel_Jnu_r -- Jᵥ(x) Bessel function of the first kind, real order ν
 *
 * GSL reference: gsl/specfunc/bessel_Jnu.c : gsl_sf_bessel_Jnu_e
 *
 * For integer ν: delegates to slc_sf_bessel_Jn_r.
 * For real ν: Debye/Olver uniform asymptotic, or forward recurrence from J0/J1.
 *
 * Dependencies: slc_sf_bessel_Jn_r (integer path), slc_sf_bessel_J0, slc_sf_bessel_J1
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_bessel_Jnu_r(bool compute_err, slc_type nu, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}
DEVICE_FUNC slc_type slc_sf_bessel_Jnu(slc_type nu, slc_type x) { return slc_sf_bessel_Jnu_r(false, nu, x).x; }

/* -------------------------------------------------------------------------
 * slc_sf_bessel_Inu_r -- Iᵥ(x) modified Bessel function, real order ν
 *
 * GSL reference: gsl/specfunc/bessel_Inu.c : gsl_sf_bessel_Inu_e
 *
 * For integer ν: delegates to slc_sf_bessel_In_r.
 * For real ν: Miller backward recurrence from large order, or Debye asymptotics.
 *
 * Dependencies: slc_sf_bessel_In_r (integer path), slc_sf_bessel_I0, slc_sf_bessel_I1
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_bessel_Inu_r(bool compute_err, slc_type nu, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}
DEVICE_FUNC slc_type slc_sf_bessel_Inu(slc_type nu, slc_type x) { return slc_sf_bessel_Inu_r(false, nu, x).x; }



#endif
