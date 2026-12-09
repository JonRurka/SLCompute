#ifndef _SLC_SPECFUNC_BESSEL_INC_
#define _SLC_SPECFUNC_BESSEL_INC_


/* =========================================================================
 * Helper forward declarations
 * ========================================================================= */

/* J0 / Y0 helpers */
slc_type slc_cheb_eval_bj0  (slc_type x);               /* J0 small-x,         t = 0.125*y²-1          */
slc_type slc_cheb_eval_by0  (slc_type x);               /* Y0 small-x,         t = 0.125*x²-1          */
slc_type slc_cheb_eval_bm0  (slc_type x);               /* J0/Y0 large-x ampl, t = 32/y²-1             */
slc_type slc_cheb_eval_bth0 (slc_type x);               /* J0/Y0 large-x phase,t = 32/y²-1             */

/* J1 / Y1 helpers */
slc_type slc_cheb_eval_bj1  (slc_type x);               /* J1 small-x,         t = 0.125*y²-1          */
slc_type slc_cheb_eval_by1  (slc_type x);               /* Y1 small-x,         t = 0.125*x²-1          */
slc_type slc_cheb_eval_bm1  (slc_type x);               /* J1/Y1 large-x ampl, t = 32/y²-1             */
slc_type slc_cheb_eval_bth1 (slc_type x);               /* J1/Y1 large-x phase,t = 32/y²-1             */

/* Shared trig helpers */
slc_type slc_sf_bessel_cos_pi4 (slc_type y, slc_type eps); /* cos(y - π/4 + eps) */
slc_type slc_sf_bessel_sin_pi4 (slc_type y, slc_type eps); /* sin(y - π/4 + eps) */

/* I0 / I0_scaled helpers */
slc_type slc_cheb_eval_bi0  (slc_type x);               /* I0 y<=3,            t = y²/4.5-1            */
slc_type slc_cheb_eval_ai0  (slc_type x);               /* I0_scaled 3<y<=8,   t = (48/y-11)/5         */
slc_type slc_cheb_eval_ai02 (slc_type x);               /* I0_scaled y>8,      t = 16/y-1              */

/* I1 / I1_scaled helpers */
slc_type slc_cheb_eval_bi1  (slc_type x);               /* I1 y<=3,            t = y²/4.5-1            */
slc_type slc_cheb_eval_ai1  (slc_type x);               /* I1_scaled 3<y<=8,   t = (48/y-11)/5         */
slc_type slc_cheb_eval_ai12 (slc_type x);               /* I1_scaled y>8,      t = 16/y-1              */

/* K0 / K0_scaled helpers */
slc_type slc_horner_k0_poly  (slc_type x);              /* K0 small-x num,     t = x²                  */
slc_type slc_horner_i0k_poly (slc_type x);              /* K0 small-x log term,t = x²/4                */
slc_type slc_cheb_eval_ak0   (slc_type x);              /* K0_scaled 1<=x<=8,  t = (16/x-9)/7          */
slc_type slc_cheb_eval_ak02  (slc_type x);              /* K0_scaled x>8,      t = 16/x-1              */

/* K1 / K1_scaled helpers */
slc_type slc_horner_k1_poly  (slc_type x);              /* K1 small-x num,     t = x²                  */
slc_type slc_horner_i1k_poly (slc_type x);              /* K1 small-x i1 term, t = x²/4                */
slc_type slc_cheb_eval_ak1   (slc_type x);              /* K1_scaled 1<=x<=8,  t = (16/x-9)/7          */
slc_type slc_cheb_eval_ak12  (slc_type x);              /* K1_scaled x>8,      t = 16/x-1              */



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
 * slc_cheb_eval_bj1 -- Chebyshev series for J1(x), |x| <= 4
 * order=11 (12 coefficients). Caller passes t = 0.125*y*y - 1, y = |x|.
 * Source: bessel_J1.c bj1_data, SLATEC besj1.
 * ------------------------------------------------------------------------- */

slc_type slc_cheb_eval_bj1(slc_type x) {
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

slc_type slc_cheb_eval_by0(slc_type x) {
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

slc_type slc_cheb_eval_by1(slc_type x) {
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
 * slc_cheb_eval_bm1 -- Chebyshev series for J1/Y1 large-x amplitude correction
 * order=20 (21 coefficients). Caller passes z = 32/y² - 1, y = |x| > 4.
 * Shared by J1, Y1. Source: bessel_amp_phase.c bm1_data.
 * ------------------------------------------------------------------------- */

slc_type slc_cheb_eval_bm1(slc_type x) {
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
 * slc_cheb_eval_bth1 -- Chebyshev series for J1/Y1 large-x phase correction
 * order=23 (24 coefficients). Caller passes z = 32/y² - 1, y = |x| > 4.
 * Shared by J1, Y1. Source: bessel_amp_phase.c bth1_data.
 * ------------------------------------------------------------------------- */

slc_type slc_cheb_eval_bth1(slc_type x) {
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


/* -------------------------------------------------------------------------
 * slc_sf_bessel_sin_pi4 -- sin(y - π/4 + eps) used in large-x Bessel evaluation
 *
 * Identical structure to slc_sf_bessel_cos_pi4; only the final combination
 * differs: (ceps·d + seps·s) / √2  where d = sin(y) - cos(y).
 * Shared by J1, Y0, Y1. Source: bessel.c:816.
 * ------------------------------------------------------------------------- */

slc_type slc_sf_bessel_sin_pi4(slc_type y, slc_type eps) {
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

slc_type slc_cheb_eval_bi0(slc_type x) {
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

slc_type slc_cheb_eval_ai0(slc_type x) {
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

slc_type slc_cheb_eval_ai02(slc_type x) {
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

slc_type slc_cheb_eval_bi1(slc_type x) {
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

slc_type slc_cheb_eval_ai1(slc_type x) {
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

slc_type slc_cheb_eval_ai12(slc_type x) {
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

slc_type slc_horner_k0_poly(slc_type x) {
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

slc_type slc_horner_i0k_poly(slc_type x) {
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

slc_type slc_cheb_eval_ak0(slc_type x) {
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

slc_type slc_cheb_eval_ak02(slc_type x) {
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

slc_type slc_horner_k1_poly(slc_type x) {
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

slc_type slc_horner_i1k_poly(slc_type x) {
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

slc_type slc_cheb_eval_ak1(slc_type x) {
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

slc_type slc_cheb_eval_ak12(slc_type x) {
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

slc_type slc_sf_bessel_J0(slc_type x) {
    slc_type y = FABS(x);
    if (y < SLC_TYPE(2.0) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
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

slc_type slc_sf_bessel_J1(slc_type x) {
    slc_type y = FABS(x);
    if (y == SLC_TYPE(0.0)) {
        return SLC_TYPE(0.0);
    } else if (y < SLC_TYPE(2.0) * SLC_TYPE(M_SQRT2) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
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

slc_type slc_sf_bessel_Y0(slc_type x) {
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

slc_type slc_sf_bessel_Y1(slc_type x) {
    if (x <= SLC_TYPE(0.0)) {
        return SLC_TYPE(SLC_NAN);
    } else if (x < SLC_TYPE(2.0) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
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

slc_type slc_sf_bessel_I0(slc_type x) {
    slc_type y = FABS(x);
    if (y < SLC_TYPE(2.0) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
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

slc_type slc_sf_bessel_I1(slc_type x) {
    slc_type y = FABS(x);
    if (y < SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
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

slc_type slc_sf_bessel_K0(slc_type x) {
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

slc_type slc_sf_bessel_K1(slc_type x) {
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

slc_type slc_sf_bessel_I0_scaled(slc_type x) {
    slc_type y = FABS(x);
    if (y < SLC_TYPE(2.0) * SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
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

slc_type slc_sf_bessel_I1_scaled(slc_type x) {
    slc_type y = FABS(x);
    if (y < SLC_TYPE(SLC_SQRT_DBL_EPSILON)) {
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

slc_type slc_sf_bessel_K0_scaled(slc_type x) {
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

slc_type slc_sf_bessel_K1_scaled(slc_type x) {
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

slc_type slc_sf_bessel_j0(slc_type x) {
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

slc_type slc_sf_bessel_j1(slc_type x) {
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

slc_type slc_sf_bessel_y0(slc_type x) {
    if (x <= SLC_TYPE(0.0)) return SLC_TYPE(SLC_NAN);
    return -cos(x) / x;
}

slc_type slc_sf_bessel_y1(slc_type x) {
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

slc_result slc_sf_bessel_zero_J0_r(bool compute_err, slc_uint_type s)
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
    slc_type err = compute_err ? SLC_TYPE(SLC_FLT_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#endif
    return SLC_RESULT(val, err);
}
slc_type slc_sf_bessel_zero_J0(slc_uint_type s) { return slc_sf_bessel_zero_J0_r(false, s).x; }
slc_result slc_sf_bessel_zero_J1_r(bool compute_err, slc_uint_type s)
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
    slc_type err = compute_err ? SLC_TYPE(SLC_FLT_EPSILON) * FABS(val) : SLC_TYPE(0.0);
#endif
    return SLC_RESULT(val, err);
}
slc_type slc_sf_bessel_zero_J1(slc_uint_type s) { return slc_sf_bessel_zero_J1_r(false, s).x; }

#endif
