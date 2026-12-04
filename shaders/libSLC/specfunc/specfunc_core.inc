#ifndef _SLC_SPECFUNC_CORE_INC_
#define _SLC_SPECFUNC_CORE_INC_

/* Trigonometric functions (gsl_sf_trig) */

slc_type slc_sf_sin (slc_type x);                    /* sin(x) with error tracking */
slc_type slc_sf_cos (slc_type x);                    /* cos(x) with error tracking */
slc_type slc_sf_sinc (slc_type x);                   /* sinc(x) = sin(PI*x)/(PI*x) */
slc_type slc_sf_lnsinh (slc_type x);                 /* log(sinh(x)) */
slc_type slc_sf_lncosh (slc_type x);                 /* log(cosh(x)) */
slc_type slc_sf_angle_restrict_symm (slc_type theta); /* restrict theta to (-PI, PI] */
slc_type slc_sf_angle_restrict_pos (slc_type theta);  /* restrict theta to [0, 2*PI) */


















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