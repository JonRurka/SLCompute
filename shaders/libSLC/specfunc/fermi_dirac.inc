#ifndef _SLC_SPECFUNC_FERMI_DIRAC_INC_
#define _SLC_SPECFUNC_FERMI_DIRAC_INC_


/* -------------------------------------------------------------------------
 * Chebyshev helpers for F₁(x)
 * a: order=21 (22 coeff), t=x,              x in [-1, 1]
 * b: order=21 (22 coeff), t=2/3*(x-1)-1,   x in [ 1, 4]
 * c: order=22 (23 coeff), t=1/3*(x-4)-1,   x in [ 4,10]
 * d: order=29 (30 coeff), t=x/10-2,        x in [10,30]; caller *= x²
 * e: order= 9 (10 coeff), t=60/x-1,        x in [30,1/√ε]; caller *= x²
 * Source: fermi_dirac.c fd_1_{a..e}_data.
 * ------------------------------------------------------------------------- */

/* F₁(x);  x in [-1,1], t=x */
DEVICE_FUNC slc_type slc_cheb_fd_1_a(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.e-19);                      dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.65e-17);                    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.612e-16);                   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.62270e-14);                 dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.5785616e-12);               dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.515104135e-10);             dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.5895779195e-9);             dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.816528764623e-7);           dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000600615242174119);       dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0101065196435973942);       dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1250000000000000000);       dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.7237719066890052793);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(1.8949340668482264365); /* j=0 */
}

/* F₁(3/2(t+1)+1);  t in [-1,1], x in [1,4] */
DEVICE_FUNC slc_type slc_cheb_fd_1_b(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.6e-17);                     dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.7e-17);                     dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.93e-16);                    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.446e-15);                   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.4230e-14);                  dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.4320e-14);                  dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.17291e-13);                 dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.399878e-12);                dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.907743e-12);                dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.39695990e-10);              dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.283965236e-9);              dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.138309573e-9);              dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.3860262660e-8);             dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.91423660640e-7);            dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.177993899484e-6);           dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.408095734499e-6);           dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000146139297161640);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.001584468020659694);        dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.010618736770218426);        dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.513510935510521222);        dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.899445098225161947);        dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(10.409136795234611872); /* j=0 */
}

/* F₁(3(t+1)+4);  t in [-1,1], x in [4,10] */
DEVICE_FUNC slc_type slc_cheb_fd_1_c(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.e-17);                      dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.4e-16);                     dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.6e-16);                     dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.23e-15);                    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.85e-15);                    dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.740e-14);                   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.3555e-13);                  dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.73067e-12);                 dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.484728e-11);                dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.0134282e-10);               dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.1848049e-10);               dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.23906372e-9);               dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.141328223e-8);              dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.9000646056e-7);             dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.31348500162e-6);            dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.64527252009e-6);            dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00003817425583020);         dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00016306958492437);         dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00058716468739423);         dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00173793640425994);         dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.24592457063193457);         dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 21.00718468237668011);        dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(56.78099449124299762); /* j=0 */
}

/* F₁(x)/x²;  t=x/10-2 in [-1,1], x in [10,30] */
DEVICE_FUNC slc_type slc_cheb_fd_1_d(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.9e-18);                     dd = tmp; /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.33e-17);                    dd = tmp; /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.56e-17);                    dd = tmp; /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.132e-16);                   dd = tmp; /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.1458e-15);                  dd = tmp; /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.1886e-15);                  dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.52987e-14);                 dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.58115e-14);                 dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.032828e-13);                dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.388852e-13);                dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.6786240e-12);               dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 9.6791550e-12);               dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.48392894e-11);              dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.248292745e-10);             dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.449310875e-10);             dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.5766090896e-9);             dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.5507129189e-9);             dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.94048035606e-8);            dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.73179452963e-8);            dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.315730237195e-7);           dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.891415690452e-7);           dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.6603474114517e-6);          dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.8548707259955e-6);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0000290151342040275);       dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000931877907705692);       dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0002913344438921266);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0008764333697726109);       dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0024837319237084326);       dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0063312525536433793);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(1.0126626021151374442); /* j=0 */
}

/* F₁(x)/x²;  t=60/x-1 in [-1,1], x in [30,1/√ε] */
DEVICE_FUNC slc_type slc_cheb_fd_1_e(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.7e-18);                     dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.9e-18);                     dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.6e-18);                     dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.9e-18);                     dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.7e-18);                     dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.27e-17);                    dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.57e-17);                    dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0002284630648400133);       dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0009138522593601060);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(1.0013707783890401683); /* j=0 */
}


/* -------------------------------------------------------------------------
 * Chebyshev helpers for F₂(x)
 * a: order=20 (21 coeff), t=x,              x in [-1, 1]
 * b: order=21 (22 coeff), t=2/3*(x-1)-1,   x in [ 1, 4]
 * c: order=19 (20 coeff), t=1/3*(x-4)-1,   x in [ 4,10]
 * d: order=29 (30 coeff), t=x/10-2,        x in [10,30]; caller *= x³
 * e: order= 3 ( 4 coeff), t=60/x-1,        x in [30,1/∛ε]; caller *= x³
 * Source: fermi_dirac.c fd_2_{a..e}_data.
 * ------------------------------------------------------------------------- */

/* F₂(x);  x in [-1,1], t=x */
DEVICE_FUNC slc_type slc_cheb_fd_2_a(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.e-19);                      dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.44e-17);                    dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.4715e-15);                  dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.37424e-14);                 dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.4203740e-12);               dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.870544166e-10);             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.32026533989e-8);            dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.0619314244895e-6);          dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0);                         dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0012708226459768508);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0208333333333333333);       dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1784163467613519713);       dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.8849670334241132182);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.1573661917148458336); /* j=0 */
}

/* F₂(3/2(t+1)+1);  t in [-1,1], x in [1,4] */
DEVICE_FUNC slc_type slc_cheb_fd_2_b(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.e-18);                      dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.2e-17);                     dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.37e-16);                    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.81e-16);                    dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.225e-15);                   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.4290e-14);                  dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.18778e-13);                 dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.24489e-13);                 dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.313223e-12);                dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.0554561e-11);               dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.72632744e-10);              dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.885817092e-9);              dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.2963497518e-8);             dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.01950028452e-7);            dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.92805649479e-7);            dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000018539661382641);        dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000237458988738779);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.001963612026198147);        dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.128773850882795229);        dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.458309885545603821);        dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.421719394793067988);        dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(16.508258811798623599); /* j=0 */
}

/* F₂(3(t+1)+4);  t in [-1,1], x in [4,10] */
DEVICE_FUNC slc_type slc_cheb_fd_2_c(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.3e-16);                     dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.39e-15);                    dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.447e-14);                   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.3531e-13);                  dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.41117e-12);                 dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.035130e-11);                dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.234229e-11);                dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.6755082e-10);               dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.94978583e-9);               dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.831510953e-8);              dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.1534528656e-7);             dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.39786238616e-6);            dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.89873660613e-6);            dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00003885607810107);         dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00016469712946921);         dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00059057505725084);         dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.12325586765966440);         dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 15.75408505947931513);        dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 81.80260488091659458);        dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(168.87129776686440711); /* j=0 */
}

/* F₂(x)/x³;  t=x/10-2 in [-1,1], x in [10,30] */
DEVICE_FUNC slc_type slc_cheb_fd_2_d(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.81e-18);                    dd = tmp; /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.394e-17);                   dd = tmp; /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.2178e-16);                  dd = tmp; /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.3429e-16);                  dd = tmp; /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.54657e-15);                 dd = tmp; /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.50162e-15);                 dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.954939e-14);                dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.938531e-14);                dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.4595431e-13);               dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.7064848e-13);               dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.07727465e-12);              dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.085771994e-11);             dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.823400534e-11);             dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.3432614122e-10);            dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.7064937566e-10);            dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.64379426579e-9);            dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.71940426300e-9);            dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.981036528154e-8);           dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.824790880436e-8);           dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.3359868615516e-7);          dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.9331564996004e-7);          dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.66844972574613e-6);         dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.86962264810663e-6);         dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00002904021914564786);      dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00009322746111846199);      dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00029139255351719932);      dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00087651191884005114);      dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00248382959047594408);      dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00633136397691958024);      dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.3459960518965277589); /* j=0 */
}

/* F₂(x)/x³;  t=60/x-1 in [-1,1], x in [30,1/∛ε] */
DEVICE_FUNC slc_type slc_cheb_fd_2_e(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.2e-19);                     dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00022846306484003205);      dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00091385225936012645);      dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.3347041117223735227); /* j=0 */
}


/* -------------------------------------------------------------------------
 * Chebyshev helpers for F₋½(x)
 * a: order=19 (20 coeff), t=x,              x in [-1, 1]
 * b: order=19 (20 coeff), t=2/3*(x-1)-1,   x in [ 1, 4]
 * c: order=24 (25 coeff), t=1/3*(x-4)-1,   x in [ 4,10]
 * d: order=29 (30 coeff), t=x/10-2,        x in [10,30]; caller *= √x
 * Source: fermi_dirac.c fd_mhalf_{a..d}_data.
 * ------------------------------------------------------------------------- */

/* F₋½(x);  x in [-1,1], t=x */
DEVICE_FUNC slc_type slc_cheb_fd_mhalf_a(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.561e-16);                   dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.0084e-15);                  dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.6816e-15);                  dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.43234e-14);                 dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.945887e-13);                dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.9621619e-12);               dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.31016571e-11);              dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.77321638e-11);              dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.894468795e-10);             dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.9760866257e-9);             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.69495091400e-8);            dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.837464037221e-7);           dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.2622936986172e-6);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.7589611449897e-6);          dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0000616495177243839);       dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0004438108265412038);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0033332848565672007);       dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0278131011214405055);       dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3697876251911153071);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(1.2663290042859741974); /* j=0 */
}

/* F₋½(3/2(t+1)+1);  t in [-1,1], x in [1,4] */
DEVICE_FUNC slc_type slc_cheb_fd_mhalf_b(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.4970e-15);                  dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.00028e-14);                 dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.59291e-14);                 dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.905277e-13);                dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.9122208e-12);               dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.3695425e-11);               dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.5072219e-12);               dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.160432795e-10);             dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.9587006215e-9);             dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.06247652607e-8);            dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.75773958291e-8);            dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.430672023181e-7);           dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.5953966033618e-6);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.5955849946915e-6);          dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0001690954939688554);       dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0009910221228704198);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0013287935412612198);       dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0299313438794694987);       dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.5809004935853417887);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(3.270796131942071484); /* j=0 */
}

/* F₋½(3(t+1)+4);  t in [-1,1], x in [4,10] */
DEVICE_FUNC slc_type slc_cheb_fd_mhalf_c(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.e-18);                      dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.6e-17);                     dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 9.7e-17);                     dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.24e-16);                    dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.64e-16);                    dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.0132e-14);                  dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.1207e-14);                  dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.83102e-13);                 dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.324897e-12);                dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.750506e-12);                dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.9430559e-11);               dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.3188423e-11);               dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.021068250e-9);              dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.130620247e-9);              dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.8503191159e-8);             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.33066786976e-7);            dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.59811582041e-7);            dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.716267414672e-6);           dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.973305225404e-6);           dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000110017890076539);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000864858907380668);        dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.005825595781828244);        dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.043946248736481554);        dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.677521118293264655);        dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(5.828283273430595507); /* j=0 */
}

/* F₋½(x)/√x;  t=x/10-2 in [-1,1], x in [10,30] */
DEVICE_FUNC slc_type slc_cheb_fd_mhalf_d(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.9e-18);                     dd = tmp; /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.6e-18);                     dd = tmp; /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.74e-17);                    dd = tmp; /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 9.60e-17);                    dd = tmp; /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.259e-16);                   dd = tmp; /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.0572e-15);                  dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.2058e-15);                  dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.6634e-15);                  dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.82002e-14);                 dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.00574e-14);                 dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.876851e-13);                dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.5261885e-12);               dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.5104999e-12);               dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.04909605e-11);              dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.747111336e-10);             dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.015201447e-10);             dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.6575790141e-9);             dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.5837381008e-9);             dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.31304165692e-8);            dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.104926666238e-7);           dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.577454162766e-7);           dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.1313072730092e-6);          dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.5126865219224e-6);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000107462396145761);       dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0000324056855537065);       dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000959406283465913);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0002759818676644382);       dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0007550198497498903);       dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0018745152720114692);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.2530744202862438709); /* j=0 */
}


/* -------------------------------------------------------------------------
 * Chebyshev helpers for F½(x)
 * a: order=22 (23 coeff), t=x,              x in [-1, 1]
 * b: order=19 (20 coeff), t=2/3*(x-1)-1,   x in [ 1, 4]
 * c: order=22 (23 coeff), t=1/3*(x-4)-1,   x in [ 4,10]
 * d: order=29 (30 coeff), t=x/10-2,        x in [10,30]; caller *= x^(3/2)
 * Source: fermi_dirac.c fd_half_{a..d}_data.
 * ------------------------------------------------------------------------- */

/* F½(x);  x in [-1,1], t=x */
DEVICE_FUNC slc_type slc_cheb_fd_half_a(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.e-19);                      dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.e-19);                      dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.9e-18);                     dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.72e-17);                    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.898e-16);                   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.3333e-15);                  dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.4147e-15);                  dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.68828e-14);                 dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.784373e-13);                dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.4497818e-12);               dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.51061890e-11);              dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.847190359e-10);             dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.3769478010e-9);             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.04290272415e-8);            dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.05777004848e-8);            dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.387648249080e-7);           dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.2426509519168e-6);          dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000452569787686193);       dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0004243667967864481);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0047094853246636182);       dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0932802275119206269);       dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.6192579515822668460);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(1.7177138871306189157); /* j=0 */
}

/* F½(3/2(t+1)+1);  t in [-1,1], x in [1,4] */
DEVICE_FUNC slc_type slc_cheb_fd_half_b(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.202e-15);                   dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.864e-15);                   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.4139e-14);                  dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.34757e-13);                 dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.170245e-12);                dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.1696e-14);                  dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.2677233e-11);               dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.10200490e-10);              dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.75594681e-10);              dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.940207234e-9);              dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.9474330632e-8);             dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.28858050706e-7);            dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.07712735394e-7);            dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000021586361321527);        dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000147663980681359);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000217443383867318);        dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.007730591500584980);        dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.218335982672476128);        dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.475545606866155737);        dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(7.651013792074984027); /* j=0 */
}

/* F½(3(t+1)+4);  t in [-1,1], x in [4,10] */
DEVICE_FUNC slc_type slc_cheb_fd_half_c(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.4e-17);                     dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.0e-17);                     dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.77e-16);                    dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.374e-15);                   dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.9414e-14);                  dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.97973e-13);                 dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.75069e-13);                 dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.710566e-12);                dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.636314e-12);                dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.20057555e-10);              dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.009678978e-9);              dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.474834942e-9);              dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.3740425009e-8);             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.35218065147e-7);            dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.78100117693e-7);            dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.678525030167e-6);           dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000027933539372803);        dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000257365680646579);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.002143341709406890);        dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.021540694914550443);        dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.503771641883577308);        dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.808344283250615592);        dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(29.584339348839816528); /* j=0 */
}

/* F½(x)/x^(3/2);  t=x/10-2 in [-1,1], x in [10,30] */
DEVICE_FUNC slc_type slc_cheb_fd_half_d(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.0e-18);                     dd = tmp; /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.59e-17);                    dd = tmp; /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.95e-17);                    dd = tmp; /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.215e-16);                   dd = tmp; /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.234e-16);                   dd = tmp; /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.0537e-15);                  dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.12933e-14);                 dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.16121e-14);                 dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.526247e-13);                dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.566891e-13);                dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.0172226e-12);               dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.2550731e-12);               dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.58778946e-11);              dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 9.14870489e-11);              dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.204765534e-10);             dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.1123226976e-9);             dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.8262599802e-9);             dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.30503160961e-8);            dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.41552276226e-8);            dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.482515450316e-7);           dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.939021084898e-7);           dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.6315287543662e-6);          dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.3352603788706e-6);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0000172223228484571);       dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000546305872688307);       dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0001690758006957347);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0005045399052400260);       dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0014207743256393359);       dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0036043405371630468);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(1.5116909434145508537); /* j=0 */
}


/* -------------------------------------------------------------------------
 * Chebyshev helpers for F³/₂(x)
 * a: order=19 (20 coeff), t=x,              x in [-1, 1]
 * b: order=21 (22 coeff), t=2/3*(x-1)-1,   x in [ 1, 4]
 * c: order=20 (21 coeff), t=1/3*(x-4)-1,   x in [ 4,10]
 * d: order=24 (25 coeff), t=x/10-2,        x in [10,30]; caller *= x^(5/2)
 * Source: fermi_dirac.c fd_3half_{a..d}_data.
 * ------------------------------------------------------------------------- */

/* F³/₂(x);  x in [-1,1], t=x */
DEVICE_FUNC slc_type slc_cheb_fd_3half_a(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.1e-18);                     dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.78e-17);                    dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.825e-16);                   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.1318e-15);                  dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.62617e-14);                 dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.255952e-13);                dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.840241e-13);                dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.8403674e-12);               dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.37297268e-11);              dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.306873139e-10);             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.5530360159e-9);             dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.05746157593e-8);            dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.802306180287e-7);           dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.8246452994606e-6);          dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000429609447738365);       dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0005943427879290297);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0156174323847845125);       dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1536371165644008069);       dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.8122168298093491444);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.0404775940601704976); /* j=0 */
}

/* F³/₂(3/2(t+1)+1);  t in [-1,1], x in [1,4] */
DEVICE_FUNC slc_type slc_cheb_fd_3half_b(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.e-18);                      dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.5e-17);                     dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.47e-16);                    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.39e-16);                    dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.0527e-14);                  dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.4192e-14);                  dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.2823e-14);                  dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.348972e-12);                dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.7894930e-11);               dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.9557340e-11);               dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.94345981e-10);              dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.011244398e-9);              dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.6826486956e-8);             dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.3173787440e-8);             dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.348059218454e-6);           dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000018357033493246);        dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000029378553381869);        dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.001477172902737439);        dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.054638356514085862);        dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.931228574387527769);        dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.574508357051880924);        dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(13.403206654624176674); /* j=0 */
}

/* F³/₂(3(t+1)+4);  t in [-1,1], x in [4,10] */
DEVICE_FUNC slc_type slc_cheb_fd_3half_c(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.8e-16);                     dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.05e-15);                    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.597e-14);                   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.491e-14);                   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.4181e-13);                  dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.4114e-13);                  dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.304658e-11);                dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.1573569e-10);               dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.9434717e-10);               dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.46328355e-9);               dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.931148453e-8);              dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.072661545e-8);              dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.4007683037e-7);             dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.04535131939e-6);            dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00006392178890410);         dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00063462245101023);         dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00798124846271395);         dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.25081415008708521);         dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.62241373362387453);         dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 43.62085156043435883);        dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(101.03685253378877642); /* j=0 */
}

/* F³/₂(x)/x^(5/2);  t=x/10-2 in [-1,1], x in [10,30] */
DEVICE_FUNC slc_type slc_cheb_fd_3half_d(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.6884e-15);                  dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.81807e-14);                 dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.57636e-14);                 dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.364275e-13);                dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.485626e-13);                dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.0407308e-12);               dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.08753212e-11);              dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.88057305e-11);              dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.380786037e-10);             dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.896540687e-10);             dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.7294556741e-9);             dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.0796532462e-9);             dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.12545670310e-8);            dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.38305056331e-8);            dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.545460071999e-7);           dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.699154670418e-7);           dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.9420132351277e-6);          dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.8243506588102e-6);          dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0000322931223232439);       dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0001040160912910890);       dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0003260229808519545);       dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0009829521424317718);       dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0027906866139659846);       dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0071239478492671463);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.6160645215171852381); /* j=0 */
}


/* -------------------------------------------------------------------------
 * Private helpers: Levin-u series accelerator and asymptotic expansion.
 * fd_neg:  evaluates F(j,x) for x < 0; fd_whiz (Levin-u step) is inlined.
 * fd_asymp: evaluates F(j,x) for large x via Sommerfeld expansion;
 *           requires slc_sf_lngamma and slc_sf_eta_int.
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_result slc_fd_neg(slc_type j, slc_type x) {
    if (x < SLC_TYPE(SLC_LOG_DBL_MIN)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    } else if (x < SLC_TYPE(-1.0) && x < -FABS(j + SLC_TYPE(1.0))) {
        /* Simple series — converges fast when x << -(j+1) */
        slc_type ex   = exp(x);
        slc_type term = ex;
        slc_type sum  = term;
        for (int n = 2; n < 100; n++) {
            slc_type rat = (SLC_TYPE(n) - SLC_TYPE(1.0)) / SLC_TYPE(n);
            term *= -ex * pow(rat, j + SLC_TYPE(1.0));
            sum  += term;
            if (FABS(term / sum) < SLC_TYPE(SLC_EPSILON)) break;
        }
        return SLC_RESULT(sum, SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(sum));
    } else {
        /* Levin-u accelerated series (Goano / Fessler et al. 1983).
         * fd_whiz inlined: maintains qnum[0..jterm] and qden[0..jterm]
         * as the Levin-u numerator/denominator table, updated each step. */
        const int itmax = 100;
        slc_type qnum[101];
        slc_type qden[101];
        slc_type s    = SLC_TYPE(0.0);
        slc_type xn   = x;
        slc_type ex   = -exp(x);
        slc_type enx  = -ex;
        slc_type f    = SLC_TYPE(0.0);
        slc_type f_prev = SLC_TYPE(0.0);
        int jterm;
        for (jterm = 0; jterm <= itmax; jterm++) {
            slc_type p    = pow(SLC_TYPE(jterm) + SLC_TYPE(1.0), j + SLC_TYPE(1.0));
            slc_type term = enx / p;
            f_prev = f;

            /* --- fd_whiz step (inlined) --- */
            if (jterm == 0) s = SLC_TYPE(0.0);
            s += term;
            slc_type it1  = SLC_TYPE(jterm) + SLC_TYPE(1.0);
            qden[jterm] = SLC_TYPE(1.0) / (term * it1 * it1);
            qnum[jterm] = s * qden[jterm];
            if (jterm > 0) {
                slc_type factor = SLC_TYPE(1.0);
                slc_type ratio  = SLC_TYPE(jterm) / it1;
                for (int ji = jterm - 1; ji >= 0; ji--) {
                    slc_type c = factor * (SLC_TYPE(ji) + SLC_TYPE(1.0)) / it1;
                    factor *= ratio;
                    qden[ji] = qden[ji+1] - c * qden[ji];
                    qnum[ji] = qnum[ji+1] - c * qnum[ji];
                }
            }
            f = qnum[0] / qden[0];
            /* --- end fd_whiz --- */

            xn += x;
            if (FABS(f - f_prev) < FABS(f) * SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) ||
                xn < SLC_TYPE(SLC_LOG_DBL_MIN)) break;
            enx *= ex;
        }
        slc_type err = FABS(f - f_prev) + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(f);
        return SLC_RESULT(f, err);
    }
}

DEVICE_FUNC slc_result slc_fd_asymp(slc_type j, slc_type x) {
    /* Sommerfeld asymptotic expansion for large x (j+2 > 0).
     * F(j,x) = cos(jπ)·F(j,-x) + 2·x^(j+1)/Γ(j+2) · Σₙ η(2n)·Γ(j+2)/((j+1-2n+2)(j+1-2n+1)·x^(2n))
     * For non-integer j the series is asymptotic and must stop when terms grow. */
    bool j_integer = FABS(j - floor(j + SLC_TYPE(0.5))) < SLC_TYPE(100.0) * SLC_TYPE(SLC_EPSILON);

    slc_result lg = slc_sf_lngamma_r(false, false, j + SLC_TYPE(2.0));

    slc_type seqn_val = SLC_TYPE(0.5);
    slc_type seqn_err = SLC_TYPE(0.0);
    slc_type xm2      = (SLC_TYPE(1.0) / x) / x;
    slc_type xgam     = SLC_TYPE(1.0);
    slc_type add      = SLC_TYPE(SLC_SQRT_DBL_MAX) * SLC_TYPE(SLC_SQRT_DBL_MAX);

    for (int n = 1; n <= 200; n++) {
        slc_type add_prev = add;
        slc_result eta = slc_sf_eta_int_r(false, 2 * n);
        xgam = xgam * xm2
             * (j + SLC_TYPE(1.0) - SLC_TYPE(2*n - 2))
             * (j + SLC_TYPE(1.0) - SLC_TYPE(2*n - 1));
        add = eta.x * xgam;
        if (!j_integer && FABS(add) > FABS(add_prev)) break;
        if (FABS(add / seqn_val) < SLC_TYPE(SLC_EPSILON)) break;
        seqn_val += add;
        seqn_err += SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(add);
    }
    seqn_err += FABS(add);

    slc_result fneg = slc_fd_neg(j, -x);

    slc_type ln_x       = log(x);
    slc_type ex_term_1  = (j + SLC_TYPE(1.0)) * ln_x;
    slc_type ex_term_2  = lg.x;
    slc_type ex_arg_val = ex_term_1 - ex_term_2;
    slc_type ex_arg_err = SLC_TYPE(SLC_EPSILON) * (FABS(ex_term_1) + FABS(ex_term_2)) + lg.y;

    slc_type ex_val = exp(ex_arg_val);
    slc_type ex_err = FABS(ex_val * ex_arg_err);

    slc_type cos_term = cos(j * SLC_TYPE(M_PI));

    slc_type val = cos_term * fneg.x + SLC_TYPE(2.0) * seqn_val * ex_val;
    slc_type err = FABS(SLC_TYPE(2.0) * ex_err * seqn_val)
                 + FABS(SLC_TYPE(2.0) * ex_val * seqn_err)
                 + FABS(cos_term) * fneg.y
                 + SLC_TYPE(4.0) * SLC_TYPE(SLC_EPSILON) * FABS(val);

    return SLC_RESULT(val, err);
}


/* -------------------------------------------------------------------------
 * Fermi-Dirac integral functions  F(j,x) = 1/Γ(j+1) ∫₀^∞ tʲ/(eᵗ⁻ˣ+1) dt
 * ------------------------------------------------------------------------- */

DEVICE_FUNC slc_result slc_sf_fermi_dirac_m1_r(bool compute_err, slc_type x) {
    slc_type val, err;
    if (x < SLC_TYPE(SLC_LOG_DBL_MIN)) {
        val = SLC_TYPE(0.0);
        err = SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(0.0)) {
        slc_type ex = exp(x);
        val = ex / (SLC_TYPE(1.0) + ex);
        err = compute_err ? SLC_TYPE(2.0) * (FABS(x) + SLC_TYPE(1.0)) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        slc_type ex = exp(-x);
        val = SLC_TYPE(1.0) / (SLC_TYPE(1.0) + ex);
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * (x + SLC_TYPE(1.0)) * ex : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_fermi_dirac_m1(slc_type x) {
    return slc_sf_fermi_dirac_m1_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_fermi_dirac_0_r(bool compute_err, slc_type x) {
    slc_type val, err;
    if (x < SLC_TYPE(SLC_LOG_DBL_MIN)) {
        val = SLC_TYPE(0.0);
        err = SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(-5.0)) {
        slc_type ex  = exp(x);
        slc_type ser = SLC_TYPE(1.0) - ex * (SLC_TYPE(0.5) - ex * (SLC_TYPE(1.0/3.0) - ex * (SLC_TYPE(0.25) - ex * (SLC_TYPE(0.2) - ex / SLC_TYPE(6.0)))));
        val = ex * ser;
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(10.0)) {
        val = log(SLC_TYPE(1.0) + exp(x));
        err = compute_err ? FABS(x * SLC_TYPE(SLC_EPSILON)) : SLC_TYPE(0.0);
    } else {
        slc_type ex = exp(-x);
        val = x + ex * (SLC_TYPE(1.0) - SLC_TYPE(0.5) * ex + ex * ex / SLC_TYPE(3.0) - ex * ex * ex / SLC_TYPE(4.0));
        err = compute_err ? (x + ex) * SLC_TYPE(SLC_EPSILON) : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_fermi_dirac_0(slc_type x) {
    return slc_sf_fermi_dirac_0_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_fermi_dirac_1_r(bool compute_err, slc_type x) {
    slc_type val, err;
    if (x < SLC_TYPE(SLC_LOG_DBL_MIN)) {
        val = SLC_TYPE(0.0);
        err = SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(-1.0)) {
        /* Goano (6) series */
        slc_type ex   = exp(x);
        slc_type term = ex;
        slc_type sum  = term;
        for (int n = 2; n < 100; n++) {
            slc_type rat = (SLC_TYPE(n) - SLC_TYPE(1.0)) / SLC_TYPE(n);
            term *= -ex * rat * rat;
            sum  += term;
            if (FABS(term / sum) < SLC_TYPE(SLC_EPSILON)) break;
        }
        val = sum;
        err = compute_err ? SLC_TYPE(2.0) * FABS(sum) * SLC_TYPE(SLC_EPSILON) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(1.0)) {
        val = slc_cheb_fd_1_a(x);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(4.0)) {
        slc_type t = SLC_TYPE(2.0 / 3.0) * (x - SLC_TYPE(1.0)) - SLC_TYPE(1.0);
        val = slc_cheb_fd_1_b(t);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(10.0)) {
        slc_type t = SLC_TYPE(1.0 / 3.0) * (x - SLC_TYPE(4.0)) - SLC_TYPE(1.0);
        val = slc_cheb_fd_1_c(t);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(30.0)) {
        slc_type t = SLC_TYPE(0.1) * x - SLC_TYPE(2.0);
        slc_type c = slc_cheb_fd_1_d(t);
        val = c * x * x;
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(1.0) / SLC_TYPE(SLC_SQRT_EPSILON)) {
        slc_type t = SLC_TYPE(60.0) / x - SLC_TYPE(1.0);
        slc_type c = slc_cheb_fd_1_e(t);
        val = c * x * x;
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(SLC_SQRT_DBL_MAX)) {
        val = SLC_TYPE(0.5) * x * x;
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        val = SLC_TYPE(SLC_NAN);
        err = SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_fermi_dirac_1(slc_type x) {
    return slc_sf_fermi_dirac_1_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_fermi_dirac_2_r(bool compute_err, slc_type x) {
    slc_type val, err;
    if (x < SLC_TYPE(SLC_LOG_DBL_MIN)) {
        val = SLC_TYPE(0.0);
        err = SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(-1.0)) {
        /* Goano (6) series */
        slc_type ex   = exp(x);
        slc_type term = ex;
        slc_type sum  = term;
        for (int n = 2; n < 100; n++) {
            slc_type rat = (SLC_TYPE(n) - SLC_TYPE(1.0)) / SLC_TYPE(n);
            term *= -ex * rat * rat * rat;
            sum  += term;
            if (FABS(term / sum) < SLC_TYPE(SLC_EPSILON)) break;
        }
        val = sum;
        err = compute_err ? SLC_TYPE(2.0) * FABS(sum) * SLC_TYPE(SLC_EPSILON) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(1.0)) {
        val = slc_cheb_fd_2_a(x);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(4.0)) {
        slc_type t = SLC_TYPE(2.0 / 3.0) * (x - SLC_TYPE(1.0)) - SLC_TYPE(1.0);
        val = slc_cheb_fd_2_b(t);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(10.0)) {
        slc_type t = SLC_TYPE(1.0 / 3.0) * (x - SLC_TYPE(4.0)) - SLC_TYPE(1.0);
        val = slc_cheb_fd_2_c(t);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(30.0)) {
        slc_type t = SLC_TYPE(0.1) * x - SLC_TYPE(2.0);
        slc_type c = slc_cheb_fd_2_d(t);
        val = c * x * x * x;
        err = compute_err ? SLC_TYPE(3.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(1.0) / SLC_TYPE(SLC_ROOT3_EPSILON)) {
        slc_type t = SLC_TYPE(60.0) / x - SLC_TYPE(1.0);
        slc_type c = slc_cheb_fd_2_e(t);
        val = c * x * x * x;
        err = compute_err ? SLC_TYPE(3.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(SLC_ROOT3_DBL_MAX)) {
        val = SLC_TYPE(1.0 / 6.0) * x * x * x;
        err = compute_err ? SLC_TYPE(3.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        val = SLC_TYPE(SLC_NAN);
        err = SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_fermi_dirac_2(slc_type x) {
    return slc_sf_fermi_dirac_2_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_fermi_dirac_mhalf_r(bool compute_err, slc_type x) {
    slc_type val, err;
    if (x < SLC_TYPE(SLC_LOG_DBL_MIN)) {
        val = SLC_TYPE(0.0);
        err = SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(-1.0)) {
        /* Goano (6) series: term factor is -ex * sqrt((n-1)/n) */
        slc_type ex   = exp(x);
        slc_type term = ex;
        slc_type sum  = term;
        for (int n = 2; n < 200; n++) {
            slc_type rat = (SLC_TYPE(n) - SLC_TYPE(1.0)) / SLC_TYPE(n);
            term *= -ex * sqrt(rat);
            sum  += term;
            if (FABS(term / sum) < SLC_TYPE(SLC_EPSILON)) break;
        }
        val = sum;
        err = compute_err ? SLC_TYPE(2.0) * FABS(sum) * SLC_TYPE(SLC_EPSILON) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(1.0)) {
        val = slc_cheb_fd_mhalf_a(x);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(4.0)) {
        slc_type t = SLC_TYPE(2.0 / 3.0) * (x - SLC_TYPE(1.0)) - SLC_TYPE(1.0);
        val = slc_cheb_fd_mhalf_b(t);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(10.0)) {
        slc_type t = SLC_TYPE(1.0 / 3.0) * (x - SLC_TYPE(4.0)) - SLC_TYPE(1.0);
        val = slc_cheb_fd_mhalf_c(t);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(30.0)) {
        slc_type rtx = sqrt(x);
        slc_type t   = SLC_TYPE(0.1) * x - SLC_TYPE(2.0);
        slc_type c   = slc_cheb_fd_mhalf_d(t);
        val = c * rtx;
        err = compute_err ? SLC_TYPE(0.5) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        return slc_fd_asymp(SLC_TYPE(-0.5), x);
    }
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_fermi_dirac_mhalf(slc_type x) {
    return slc_sf_fermi_dirac_mhalf_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_fermi_dirac_half_r(bool compute_err, slc_type x) {
    slc_type val, err;
    if (x < SLC_TYPE(SLC_LOG_DBL_MIN)) {
        val = SLC_TYPE(0.0);
        err = SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(-1.0)) {
        /* Goano (6) series: term factor is -ex * rat^(3/2) */
        slc_type ex   = exp(x);
        slc_type term = ex;
        slc_type sum  = term;
        for (int n = 2; n < 100; n++) {
            slc_type rat = (SLC_TYPE(n) - SLC_TYPE(1.0)) / SLC_TYPE(n);
            term *= -ex * rat * sqrt(rat);
            sum  += term;
            if (FABS(term / sum) < SLC_TYPE(SLC_EPSILON)) break;
        }
        val = sum;
        err = compute_err ? SLC_TYPE(2.0) * FABS(sum) * SLC_TYPE(SLC_EPSILON) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(1.0)) {
        val = slc_cheb_fd_half_a(x);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(4.0)) {
        slc_type t = SLC_TYPE(2.0 / 3.0) * (x - SLC_TYPE(1.0)) - SLC_TYPE(1.0);
        val = slc_cheb_fd_half_b(t);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(10.0)) {
        slc_type t = SLC_TYPE(1.0 / 3.0) * (x - SLC_TYPE(4.0)) - SLC_TYPE(1.0);
        val = slc_cheb_fd_half_c(t);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(30.0)) {
        slc_type x32 = x * sqrt(x);
        slc_type t   = SLC_TYPE(0.1) * x - SLC_TYPE(2.0);
        slc_type c   = slc_cheb_fd_half_d(t);
        val = c * x32;
        err = compute_err ? SLC_TYPE(1.5) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        return slc_fd_asymp(SLC_TYPE(0.5), x);
    }
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_fermi_dirac_half(slc_type x) {
    return slc_sf_fermi_dirac_half_r(false, x).x;
}

DEVICE_FUNC slc_result slc_sf_fermi_dirac_3half_r(bool compute_err, slc_type x) {
    slc_type val, err;
    if (x < SLC_TYPE(SLC_LOG_DBL_MIN)) {
        val = SLC_TYPE(0.0);
        err = SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(-1.0)) {
        /* Goano (6) series: term factor is -ex * rat^(5/2) */
        slc_type ex   = exp(x);
        slc_type term = ex;
        slc_type sum  = term;
        for (int n = 2; n < 100; n++) {
            slc_type rat = (SLC_TYPE(n) - SLC_TYPE(1.0)) / SLC_TYPE(n);
            term *= -ex * rat * rat * sqrt(rat);
            sum  += term;
            if (FABS(term / sum) < SLC_TYPE(SLC_EPSILON)) break;
        }
        val = sum;
        err = compute_err ? SLC_TYPE(2.0) * FABS(sum) * SLC_TYPE(SLC_EPSILON) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(1.0)) {
        val = slc_cheb_fd_3half_a(x);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(4.0)) {
        slc_type t = SLC_TYPE(2.0 / 3.0) * (x - SLC_TYPE(1.0)) - SLC_TYPE(1.0);
        val = slc_cheb_fd_3half_b(t);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(10.0)) {
        slc_type t = SLC_TYPE(1.0 / 3.0) * (x - SLC_TYPE(4.0)) - SLC_TYPE(1.0);
        val = slc_cheb_fd_3half_c(t);
        err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(30.0)) {
        slc_type x52 = x * x * sqrt(x);
        slc_type t   = SLC_TYPE(0.1) * x - SLC_TYPE(2.0);
        slc_type c   = slc_cheb_fd_3half_d(t);
        val = c * x52;
        err = compute_err ? SLC_TYPE(2.5) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        return slc_fd_asymp(SLC_TYPE(1.5), x);
    }
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_fermi_dirac_3half(slc_type x) {
    return slc_sf_fermi_dirac_3half_r(false, x).x;
}

/* -------------------------------------------------------------------------
 * slc_fd_nint -- Fⱼ(x) for negative integer order j < −1
 *
 * GSL reference: gsl/specfunc/fermi_dirac.c : fd_nint (static)
 *
 * Polynomial expansion in e^x for x < 0, direct sum for x >= 0.
 * Handles orders down to j = -(nsize) = -101.
 *
 * Dependencies: SLC_EPSILON, SLC_NAN, FABS, exp, pow,
 *               SLC_TYPE, SLC_RESULT, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_fd_nint(bool compute_err, int j, slc_type x)
{
    /* j must be <= -2; rejects orders below -101 (nsize limit) */
    if (j >= -1 || j < -101)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    int n = -(j + 1);   /* 1 <= n <= 100 */

    /* Build Euler-Frobenius polynomial coefficients qcoeff[1..n] */
    slc_type qcoeff[101];
    qcoeff[1] = SLC_TYPE(1.0);
    for (int k = 2; k <= n; k++) {
        qcoeff[k] = -qcoeff[k-1];
        for (int i = k-1; i >= 2; i--)
            qcoeff[i] = SLC_TYPE(i) * qcoeff[i] - SLC_TYPE(k - (i-1)) * qcoeff[i-1];
    }

    /* Horner evaluation; choose a = exp(-|x|) so a <= 1 for stability */
    slc_type a, f;
    if (x >= SLC_TYPE(0.0)) {
        a = exp(-x);
        f = qcoeff[1];
        for (int i = 2; i <= n; i++)
            f = f * a + qcoeff[i];
    } else {
        a = exp(x);
        f = qcoeff[n];
        for (int i = n-1; i >= 1; i--)
            f = f * a + qcoeff[i];
    }

    slc_type p   = pow(SLC_TYPE(1.0) + a, SLC_TYPE(j));
    slc_type val = f * a * p;
    slc_type err = compute_err ? SLC_TYPE(3.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * slc_fd_series_int -- Fⱼ(x) series for integer j >= 3, 0 < x < 1.5
 *
 * GSL reference: gsl/specfunc/fermi_dirac.c : fd_series_int (static)
 *
 * Two-part series:
 *   Part 1 — eta-function series: Σ_{n=0}^{j+2} η(j+1−n)·xⁿ/n!
 *             (sums until |del/sum| < eps or n = j+2)
 *   Part 2 — tail correction for j < 32:
 *             x^j/j! · Σ_{m=2}^{23} η(1−2m)·x^(2m)/((j+2m)(j+2m−1))
 *
 * Dependencies: slc_sf_eta_int_r, slc_sf_fact, slc_sf_pow_int,
 *               SLC_EPSILON, FABS, SLC_TYPE, SLC_RESULT, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_fd_series_int(bool compute_err, int j, slc_type x)
{
    /* Part 1: η-function series Σ_{n=0}^{j+2} η(j+1−n)·xⁿ/n! */
    slc_type pow_factor = SLC_TYPE(1.0);
    slc_type sum = slc_sf_eta_int(j + 1);

    for (int n = 1; n <= j + 2; n++) {
        pow_factor *= x / SLC_TYPE(n);
        slc_type del = pow_factor * slc_sf_eta_int(j + 1 - n);
        sum += del;
        if (FABS(del / sum) < SLC_TYPE(SLC_EPSILON)) break;
    }

    /* Part 2: tail correction for j < 32 (negative-argument η terms)
     * Σ_{m=2}^{23} η(1−2m)·x^(j+2m)·j!/(j+2m)!   [Goano series residual] */
    if (j < 32) {
        slc_type jfact = slc_sf_fact(slc_uint_type(j));
        slc_type pre2  = slc_sf_pow_int(x, j) / jfact;

        pow_factor = x * x * x * x
                   / SLC_TYPE((j+4) * (j+3) * (j+2) * (j+1));   /* m=2 */
        slc_type sum2 = slc_sf_eta_int(-3) * pow_factor;

        for (int m = 3; m < 24; m++) {
            pow_factor *= x * x / SLC_TYPE((j + 2*m) * (j + 2*m - 1));
            sum2 += slc_sf_eta_int(1 - 2*m) * pow_factor;
        }

        sum += pre2 * sum2;
    }

    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(sum) : SLC_TYPE(0.0);
    return SLC_RESULT(sum, err);
}

/* -------------------------------------------------------------------------
 * slc_fd_UMseries_int -- Fⱼ(x) Ulrich-Männer series, integer j >= 3, x >= 1.5
 *
 * GSL reference: gsl/specfunc/fermi_dirac.c : fd_UMseries_int (static)
 *
 * Fallback when slc_fd_asymp fails.
 *   pre = x^(j+1) / (j+1)!  (log-domain when x >= 500 or j >= 80)
 *   Alternating sum: S = 1 + Σ_{n odd} del(n) − Σ_{n even} del(n)
 *   del(n) = (j+1)·U(1,j+2,nx) − ₁F₁(1;j+2;−nx)
 *
 * Two implementations selected by SLC_FD_UMSE_USE_HYPERG (default false):
 *   false → _kl: U and ₁F₁ inlined via K-L recurrence (no external deps)
 *   true  → _hg: delegates to slc_sf_hyperg_U_int / slc_sf_hyperg_1F1_int
 * ------------------------------------------------------------------------- */

#ifndef SLC_FD_UMSE_USE_HYPERG
#define SLC_FD_UMSE_USE_HYPERG true
#endif

/* _kl variant — K-L recurrence inlines U(1;j+2;z) and ₁F₁(1;j+2;−z):
 *   K₀ = e^{−z}/z,  L₀ = (2 − e^{−z})/z
 *   Kₘ = m/z · L_{m−1},   Lₘ = 2/z + m/z · K_{m−1}
 *   del = (j+1)·Kⱼ
 * Dependencies: slc_sf_pow_int, slc_sf_fact, slc_sf_lngamma_r,
 *               slc_sf_exp_mult_r, SLC_EPSILON, FABS, log, exp */
DEVICE_FUNC slc_result slc_fd_UMseries_int_kl(bool compute_err, int j, slc_type x)
{
    const int nmax = 2000;
    slc_type sum_even = SLC_TYPE(1.0);
    slc_type sum_odd  = SLC_TYPE(0.0);

    int n;
    for (n = 1; n < nmax; n += 2) {       /* odd-n terms: add */
        slc_type z  = SLC_TYPE(n) * x;
        slc_type ez = exp(-z);
        slc_type K  = ez / z;
        slc_type L  = (SLC_TYPE(2.0) - ez) / z;
        for (int m = 1; m <= j; m++) {
            slc_type Kn = SLC_TYPE(m) / z * L;
            slc_type Ln = SLC_TYPE(2.0) / z + SLC_TYPE(m) / z * K;
            K = Kn;  L = Ln;
        }
        slc_type del = SLC_TYPE(j + 1) * K;
        sum_odd += del;
        if (FABS(del / sum_odd) < SLC_TYPE(SLC_EPSILON)) break;
    }
    for (n = 2; n < nmax; n += 2) {       /* even-n terms: subtract */
        slc_type z  = SLC_TYPE(n) * x;
        slc_type ez = exp(-z);
        slc_type K  = ez / z;
        slc_type L  = (SLC_TYPE(2.0) - ez) / z;
        for (int m = 1; m <= j; m++) {
            slc_type Kn = SLC_TYPE(m) / z * L;
            slc_type Ln = SLC_TYPE(2.0) / z + SLC_TYPE(m) / z * K;
            K = Kn;  L = Ln;
        }
        slc_type del = SLC_TYPE(j + 1) * K;
        sum_even -= del;
        if (FABS(del / sum_even) < SLC_TYPE(SLC_EPSILON)) break;
    }

    slc_type S = sum_even + sum_odd;
    slc_type val;
    if (x < SLC_TYPE(500.0) && j < 80) {
        slc_type pre = slc_sf_pow_int(x, j + 1) / slc_sf_fact(slc_uint_type(j + 1));
        val = pre * S;
    } else {
        slc_type lngamma = slc_sf_lngamma_r(false, false, SLC_TYPE(j + 2)).x;
        slc_type lnpre   = SLC_TYPE(j + 1) * log(x) - lngamma;
        val = slc_sf_exp_mult_r(false, lnpre, S).x;
    }
    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* _hg variant — calls slc_sf_hyperg_U_int / slc_sf_hyperg_1F1_int directly
 *   del(n) = (j+1)·U(1,j+2,nx) − ₁F₁(1,j+2,−nx)
 * Dependencies: slc_sf_hyperg_U_int_r, slc_sf_hyperg_1F1_int_r,
 *               slc_sf_pow_int, slc_sf_fact, slc_sf_lngamma_r,
 *               slc_sf_exp_mult_r, SLC_EPSILON, FABS, log */
DEVICE_FUNC slc_result slc_fd_UMseries_int_hg(bool compute_err, int j, slc_type x)
{
    const int nmax = 2000;
    slc_type sum_even = SLC_TYPE(1.0);
    slc_type sum_odd  = SLC_TYPE(0.0);

    int n;
    for (n = 1; n < nmax; n += 2) {       /* odd-n terms: add */
        slc_type z   = SLC_TYPE(n) * x;
        slc_type U   = slc_sf_hyperg_U_int(1, j + 2, z);
        slc_type M   = slc_sf_hyperg_1F1_int(1, j + 2, -z);
        slc_type del = SLC_TYPE(j + 1) * U - M;
        sum_odd += del;
        if (FABS(del / sum_odd) < SLC_TYPE(SLC_EPSILON)) break;
    }
    for (n = 2; n < nmax; n += 2) {       /* even-n terms: subtract */
        slc_type z   = SLC_TYPE(n) * x;
        slc_type U   = slc_sf_hyperg_U_int(1, j + 2, z);
        slc_type M   = slc_sf_hyperg_1F1_int(1, j + 2, -z);
        slc_type del = SLC_TYPE(j + 1) * U - M;
        sum_even -= del;
        if (FABS(del / sum_even) < SLC_TYPE(SLC_EPSILON)) break;
    }

    slc_type S = sum_even + sum_odd;
    slc_type val;
    if (x < SLC_TYPE(500.0) && j < 80) {
        slc_type pre = slc_sf_pow_int(x, j + 1) / slc_sf_fact(slc_uint_type(j + 1));
        val = pre * S;
    } else {
        slc_type lngamma = slc_sf_lngamma_r(false, false, SLC_TYPE(j + 2)).x;
        slc_type lnpre   = SLC_TYPE(j + 1) * log(x) - lngamma;
        val = slc_sf_exp_mult_r(false, lnpre, S).x;
    }
    slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_result slc_fd_UMseries_int(bool compute_err, int j, slc_type x)
{
    if (SLC_FD_UMSE_USE_HYPERG)
        return slc_fd_UMseries_int_hg(compute_err, j, x);
    return slc_fd_UMseries_int_kl(compute_err, j, x);
}

/* -------------------------------------------------------------------------
 * slc_sf_fermi_dirac_int_r -- Fⱼ(x) for general integer order j
 *
 * GSL reference: gsl/specfunc/fermi_dirac.c : gsl_sf_fermi_dirac_int_e
 *
 * Dispatch table:
 *   j < -1          : slc_fd_nint
 *   j == -1         : slc_sf_fermi_dirac_m1_r
 *   j == 0          : slc_sf_fermi_dirac_0_r
 *   j == 1          : slc_sf_fermi_dirac_1_r
 *   j == 2          : slc_sf_fermi_dirac_2_r
 *   j >= 3, x < 0   : slc_fd_neg
 *   j >= 3, x == 0  : slc_sf_eta_int_r(compute_err, j+1)
 *   j >= 3, x < 1.5 : slc_fd_series_int
 *   j >= 3, x >= 1.5: slc_fd_asymp; on failure → slc_fd_UMseries_int
 *
 * Dependencies: slc_sf_fermi_dirac_m1_r, slc_sf_fermi_dirac_0_r,
 *               slc_sf_fermi_dirac_1_r, slc_sf_fermi_dirac_2_r,
 *               slc_fd_neg, slc_sf_eta_int_r,
 *               slc_fd_series_int, slc_fd_asymp, slc_fd_UMseries_int,
 *               slc_fd_nint, SLC_EPSILON, FABS, SLC_TYPE, SLC_RESULT, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_fermi_dirac_int_r(bool compute_err, int j, slc_type x)
{
    if (j < -1) {
        return slc_fd_nint(compute_err, j, x);
    } else if (j == -1) {
        return slc_sf_fermi_dirac_m1_r(compute_err, x);
    } else if (j == 0) {
        return slc_sf_fermi_dirac_0_r(compute_err, x);
    } else if (j == 1) {
        return slc_sf_fermi_dirac_1_r(compute_err, x);
    } else if (j == 2) {
        return slc_sf_fermi_dirac_2_r(compute_err, x);
    } else if (x < SLC_TYPE(0.0)) {
        /* slc_fd_neg has no compute_err param — zero err when not requested */
        slc_result r = slc_fd_neg(SLC_TYPE(j), x);
        return SLC_RESULT(r.x, compute_err ? r.y : SLC_TYPE(0.0));
    } else if (x == SLC_TYPE(0.0)) {
        return slc_sf_eta_int_r(compute_err, j + 1);
    } else if (x < SLC_TYPE(1.5)) {
        return slc_fd_series_int(compute_err, j, x);
    } else {
        /* slc_fd_asymp has no status code; overflow surfaces as inf/NaN */
        slc_result fa = slc_fd_asymp(SLC_TYPE(j), x);
        if (!isinf(fa.x) && !isnan(fa.x)) {
            slc_type err = fa.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(fa.x);
            return SLC_RESULT(fa.x, compute_err ? err : SLC_TYPE(0.0));
        }
        return slc_fd_UMseries_int(compute_err, j, x);
    }
}

DEVICE_FUNC slc_type slc_sf_fermi_dirac_int(int j, slc_type x)
{
    return slc_sf_fermi_dirac_int_r(false, j, x).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_fermi_dirac_inc_0_r -- incomplete F-D integral F₀^inc(x,b)
 *
 * GSL reference: gsl/specfunc/fermi_dirac.c : gsl_sf_fermi_dirac_inc_0_e
 * [Goano p. 222]
 *
 * F₀^inc(x,b) = F₀(b−x) − (b−x) = log(1+e^(b−x)) − (b−x)
 *
 * Branches:
 *   b < 0  : NAN (domain error)
 *   b >= 0 : arg = b−x; val = slc_sf_fermi_dirac_0(arg) − arg
 *            err = f0.err + eps*(|x| + |b|)
 *
 * Dependencies: slc_sf_fermi_dirac_0_r, SLC_EPSILON, SLC_NAN, FABS,
 *               SLC_TYPE, SLC_RESULT, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_fermi_dirac_inc_0_r(bool compute_err, slc_type x, slc_type b)
{
    if (b < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type arg  = b - x;
    slc_result f0 = slc_sf_fermi_dirac_0_r(compute_err, arg);
    slc_type val  = f0.x - arg;
    slc_type err  = compute_err
                  ? f0.y + SLC_TYPE(SLC_EPSILON) * (FABS(x) + FABS(b))
                  : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_fermi_dirac_inc_0(slc_type x, slc_type b)
{
    return slc_sf_fermi_dirac_inc_0_r(false, x, b).x;
}

#endif
