#ifndef _SLC_SPECFUNC_CORE_INC_
#define _SLC_SPECFUNC_CORE_INC_

/* Trigonometric functions (gsl_sf_trig) */

slc_type slc_sf_sin (bool gpu, slc_type x);                    /* sin(x) with error tracking */
slc_type slc_sf_cos (bool gpu, slc_type x);                    /* cos(x) with error tracking */
slc_type slc_sf_sinc (bool gpu, slc_type x);                   /* sinc(x) = sin(PI*x)/(PI*x) */
slc_type slc_sf_lnsinh (bool gpu, slc_type x);                 /* log(sinh(x)) */
slc_type slc_sf_lncosh (bool gpu, slc_type x);                 /* log(cosh(x)) */
slc_type slc_sf_angle_restrict_symm (bool gpu, slc_type theta); /* restrict theta to (-PI, PI] */
slc_type slc_sf_angle_restrict_pos (bool gpu, slc_type theta);  /* restrict theta to [0, 2*PI) */

/* Exponential functions (gsl_sf_exp) */

slc_type slc_sf_exp      (bool gpu, slc_type x);               /* e^x with error estimate */
slc_type slc_sf_expm1    (bool gpu, slc_type x);               /* e^x - 1, accurate for small x */
slc_type slc_sf_exprel   (bool gpu, slc_type x);               /* (e^x - 1)/x, accurate near x=0 */
slc_type slc_sf_exprel_2 (bool gpu, slc_type x);               /* 2(e^x - 1 - x)/x^2 */

/* Logarithm functions (gsl_sf_log) */

slc_type slc_sf_log           (bool gpu, slc_type x);          /* log(x) */
slc_type slc_sf_log_abs       (bool gpu, slc_type x);          /* log|x| */
slc_type slc_sf_log_1plusx    (bool gpu, slc_type x);          /* log(1+x), accurate near x=0 */
slc_type slc_sf_log_1plusx_mx (bool gpu, slc_type x);          /* log(1+x) - x */

/* Error functions (gsl_sf_erf) */

slc_type slc_sf_erfc      (bool gpu, slc_type x);              /* erfc(x) = 1 - erf(x), stable for large x */
slc_type slc_sf_log_erfc  (bool gpu, slc_type x);              /* log(erfc(x)) */
slc_type slc_sf_erf       (bool gpu, slc_type x);              /* erf(x) = (2/sqrt(pi)) * integral_0^x exp(-t^2) dt */
slc_type slc_sf_erf_Z     (bool gpu, slc_type x);              /* Z(x) = exp(-x^2/2) / sqrt(2*pi), normal PDF */
slc_type slc_sf_erf_Q     (bool gpu, slc_type x);              /* Q(x) = P(X > x) for X~N(0,1), normal tail */
slc_type slc_sf_hazard    (bool gpu, slc_type x);              /* H(x) = Z(x)/Q(x), inverse Mills ratio */

/* Bessel functions (gsl_sf_bessel) */

slc_type slc_sf_bessel_J0        (bool gpu, slc_type x);      /* J₀(x) regular cylindrical Bessel */
slc_type slc_sf_bessel_J1        (bool gpu, slc_type x);      /* J₁(x) */
slc_type slc_sf_bessel_Y0        (bool gpu, slc_type x);      /* Y₀(x) irregular cylindrical Bessel */
slc_type slc_sf_bessel_Y1        (bool gpu, slc_type x);      /* Y₁(x) */
slc_type slc_sf_bessel_I0        (bool gpu, slc_type x);      /* I₀(x) modified cylindrical Bessel, regular */
slc_type slc_sf_bessel_I1        (bool gpu, slc_type x);      /* I₁(x) */
slc_type slc_sf_bessel_K0        (bool gpu, slc_type x);      /* K₀(x) modified cylindrical Bessel, irregular */
slc_type slc_sf_bessel_K1        (bool gpu, slc_type x);      /* K₁(x) */
slc_type slc_sf_bessel_I0_scaled (bool gpu, slc_type x);      /* e^(-|x|)·I₀(x) */
slc_type slc_sf_bessel_I1_scaled (bool gpu, slc_type x);      /* e^(-|x|)·I₁(x) */
slc_type slc_sf_bessel_K0_scaled (bool gpu, slc_type x);      /* e^x·K₀(x) */
slc_type slc_sf_bessel_K1_scaled (bool gpu, slc_type x);      /* e^x·K₁(x) */
slc_type slc_sf_bessel_j0        (bool gpu, slc_type x);      /* j₀(x) = sin(x)/x, spherical Bessel */
slc_type slc_sf_bessel_j1        (bool gpu, slc_type x);      /* j₁(x) = sin(x)/x² - cos(x)/x */
slc_type slc_sf_bessel_y0        (bool gpu, slc_type x);      /* y₀(x) irregular spherical Bessel */
slc_type slc_sf_bessel_y1        (bool gpu, slc_type x);      /* y₁(x) */


















#include "airy.inc"
#include "alf.inc"
#include "bessel.inc"
#include "clausen.inc"
#include "coulomb.inc"
#include "coupling.inc"
#include "dawson.inc"
#include "debye.inc"
#include "dilog.inc"
#include "elementary.inc"
#include "ellint.inc"
#include "elljac.inc"
#include "erf.inc"
#include "exp.inc"
#include "fermi_dirac.inc"
#include "gamma.inc"
#include "gegenbauer.inc"
#include "hermite.inc"
#include "hyperg.inc"
#include "laguerre.inc"
#include "lambert.inc"
#include "legendre.inc"
#include "log.inc"
#include "mathieu.inc"
#include "pow_int.inc"
#include "psi.inc"
#include "sincos_pi.inc"
#include "synchrotron.inc"
#include "transport.inc"
#include "trig.inc"
#include "zeta.inc"

#endif