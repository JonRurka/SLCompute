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

/* Exact sin/cos at multiples of π (gsl_sf_sincos_pi) */

slc_type slc_sf_sin_pi (bool gpu, slc_type x); /* sin(πx), exact for integer x */
slc_type slc_sf_cos_pi (bool gpu, slc_type x); /* cos(πx), exact for integer x */

/* Exponential functions (gsl_sf_exp) */

slc_type slc_sf_exp      (slc_type x);                         /* e^x */
slc_type slc_sf_expm1    (bool gpu, slc_type x);               /* e^x - 1, accurate for small x */
slc_type slc_sf_exprel   (bool gpu, slc_type x);               /* (e^x - 1)/x, accurate near x=0 */
slc_type slc_sf_exprel_2 (bool gpu, slc_type x);               /* 2(e^x - 1 - x)/x^2 */

/* Logarithm functions (gsl_sf_log) */

slc_type slc_sf_log           (slc_type x);                    /* log(x) */
slc_type slc_sf_log_abs       (slc_type x);                    /* log|x| */
slc_type slc_sf_log_1plusx    (bool gpu, slc_type x);          /* log(1+x), accurate near x=0 */
slc_type slc_sf_log_1plusx_mx (bool gpu, slc_type x);          /* log(1+x) - x */

/* Error functions (gsl_sf_erf) */

slc_type slc_sf_erfc      (bool gpu, slc_type x);              /* erfc(x) = 1 - erf(x), stable for large x */
slc_type slc_sf_log_erfc  (bool gpu, slc_type x);              /* log(erfc(x)) */
slc_type slc_sf_erf       (bool gpu, slc_type x);              /* erf(x) = (2/sqrt(pi)) * integral_0^x exp(-t^2) dt */
slc_type slc_sf_erf_Z     (slc_type x);                        /* Z(x) = exp(-x^2/2) / sqrt(2*pi), normal PDF */
slc_type slc_sf_erf_Q     (bool gpu, slc_type x);              /* Q(x) = P(X > x) for X~N(0,1), normal tail */
slc_type slc_sf_hazard    (bool gpu, slc_type x);              /* H(x) = Z(x)/Q(x), inverse Mills ratio */

/* Dawson integral (gsl_sf_dawson) */

slc_result slc_sf_dawson_r (bool compute_err, slc_type x); /* Daw(x) with error estimate */
slc_type   slc_sf_dawson   (slc_type x);                   /* Daw(x) = e^(−x²) ∫₀ˣ e^(t²) dt */

/* Bessel functions (gsl_sf_bessel) */

slc_type slc_sf_bessel_J0        (slc_type x);                /* J₀(x) regular cylindrical Bessel */
slc_type slc_sf_bessel_J1        (slc_type x);                /* J₁(x) */
slc_type slc_sf_bessel_Y0        (slc_type x);                /* Y₀(x) irregular cylindrical Bessel */
slc_type slc_sf_bessel_Y1        (slc_type x);                /* Y₁(x) */
slc_type slc_sf_bessel_I0        (slc_type x);                /* I₀(x) modified cylindrical Bessel, regular */
slc_type slc_sf_bessel_I1        (slc_type x);                /* I₁(x) */
slc_type slc_sf_bessel_K0        (slc_type x);                /* K₀(x) modified cylindrical Bessel, irregular */
slc_type slc_sf_bessel_K1        (slc_type x);                /* K₁(x) */
slc_type slc_sf_bessel_I0_scaled (slc_type x);                /* e^(-|x|)·I₀(x) */
slc_type slc_sf_bessel_I1_scaled (slc_type x);                /* e^(-|x|)·I₁(x) */
slc_type slc_sf_bessel_K0_scaled (slc_type x);                /* e^x·K₀(x) */
slc_type slc_sf_bessel_K1_scaled (slc_type x);                /* e^x·K₁(x) */
slc_type slc_sf_bessel_j0        (slc_type x);                /* j₀(x) = sin(x)/x, spherical Bessel */
slc_type slc_sf_bessel_j1        (slc_type x);                /* j₁(x) = sin(x)/x² - cos(x)/x */
slc_type slc_sf_bessel_y0        (slc_type x);                /* y₀(x) irregular spherical Bessel */
slc_type slc_sf_bessel_y1        (slc_type x);                /* y₁(x) */

/* Transport functions (gsl_sf_transport) */

slc_result slc_sf_transport_2_r (bool compute_err, slc_type x); /* J(2,x) with error estimate */
slc_type   slc_sf_transport_2   (slc_type x);                   /* J(2,x) = ∫₀ˣ t²eᵗ/(eᵗ−1)² dt */
slc_result slc_sf_transport_3_r (bool compute_err, slc_type x); /* J(3,x) with error estimate */
slc_type   slc_sf_transport_3   (slc_type x);                   /* J(3,x) */
slc_result slc_sf_transport_4_r (bool compute_err, slc_type x); /* J(4,x) with error estimate */
slc_type   slc_sf_transport_4   (slc_type x);                   /* J(4,x) */
slc_result slc_sf_transport_5_r (bool compute_err, slc_type x); /* J(5,x) with error estimate */
slc_type   slc_sf_transport_5   (slc_type x);                   /* J(5,x) */

/* Debye functions (gsl_sf_debye) */

slc_result slc_sf_debye_1_r (bool compute_err, slc_type x); /* D(1,x) with error estimate */
slc_type   slc_sf_debye_1   (slc_type x);                   /* D(1,x) = (1/x)∫₀ˣ t/(eᵗ−1) dt */
slc_result slc_sf_debye_2_r (bool compute_err, slc_type x); /* D(2,x) with error estimate */
slc_type   slc_sf_debye_2   (slc_type x);                   /* D(2,x) = (2/x²)∫₀ˣ t²/(eᵗ−1) dt */
slc_result slc_sf_debye_3_r (bool compute_err, slc_type x); /* D(3,x) with error estimate */
slc_type   slc_sf_debye_3   (slc_type x);                   /* D(3,x) = (3/x³)∫₀ˣ t³/(eᵗ−1) dt */
slc_result slc_sf_debye_4_r (bool compute_err, slc_type x); /* D(4,x) with error estimate */
slc_type   slc_sf_debye_4   (slc_type x);                   /* D(4,x) = (4/x⁴)∫₀ˣ t⁴/(eᵗ−1) dt */
slc_result slc_sf_debye_5_r (bool compute_err, slc_type x); /* D(5,x) with error estimate */
slc_type   slc_sf_debye_5   (slc_type x);                   /* D(5,x) = (5/x⁵)∫₀ˣ t⁵/(eᵗ−1) dt */
slc_result slc_sf_debye_6_r (bool compute_err, slc_type x); /* D(6,x) with error estimate */
slc_type   slc_sf_debye_6   (slc_type x);                   /* D(6,x) = (6/x⁶)∫₀ˣ t⁶/(eᵗ−1) dt */

/* Fermi-Dirac functions (gsl_sf_fermi_dirac) */

slc_result slc_sf_fermi_dirac_m1_r    (bool compute_err, slc_type x); /* F₋₁(x) with error estimate */
slc_type   slc_sf_fermi_dirac_m1      (slc_type x);                   /* F₋₁(x) = eˣ/(1+eˣ) */
slc_result slc_sf_fermi_dirac_0_r     (bool compute_err, slc_type x); /* F₀(x) with error estimate */
slc_type   slc_sf_fermi_dirac_0       (slc_type x);                   /* F₀(x) = log(1+eˣ) */
slc_result slc_sf_fermi_dirac_1_r     (bool compute_err, slc_type x); /* F₁(x) with error estimate */
slc_type   slc_sf_fermi_dirac_1       (slc_type x);                   /* F₁(x) = ∫₀^∞ t/(eᵗ⁻ˣ+1) dt */
slc_result slc_sf_fermi_dirac_2_r     (bool compute_err, slc_type x); /* F₂(x) with error estimate */
slc_type   slc_sf_fermi_dirac_2       (slc_type x);                   /* F₂(x) = (1/2)∫₀^∞ t²/(eᵗ⁻ˣ+1) dt */
slc_result slc_sf_fermi_dirac_mhalf_r (bool compute_err, slc_type x); /* F₋½(x) with error estimate */
slc_type   slc_sf_fermi_dirac_mhalf   (slc_type x);                   /* F₋½(x) */
slc_result slc_sf_fermi_dirac_half_r  (bool compute_err, slc_type x); /* F½(x) with error estimate */
slc_type   slc_sf_fermi_dirac_half    (slc_type x);                   /* F½(x) */
slc_result slc_sf_fermi_dirac_3half_r (bool compute_err, slc_type x); /* F³/₂(x) with error estimate */
slc_type   slc_sf_fermi_dirac_3half   (slc_type x);                   /* F³/₂(x) */

/* Gamma functions (gsl_sf_gamma) — section 3a */

slc_result slc_sf_lngamma_r   (bool compute_err, bool gpu, slc_type x); /* ln|Γ(x)| with error estimate */
slc_type   slc_sf_lngamma     (bool gpu, slc_type x);                   /* ln|Γ(x)|, x not a negative integer */
slc_result slc_sf_gamma_r     (bool compute_err, bool gpu, slc_type x); /* Γ(x) with error estimate */
slc_type   slc_sf_gamma       (bool gpu, slc_type x);                   /* Γ(x) */
slc_result slc_sf_gammastar_r (bool compute_err, bool gpu, slc_type x); /* Γ*(x) = Γ(x)/(√(2π) x^(x−½) e^(−x)), x > 0 */
slc_type   slc_sf_gammastar   (bool gpu, slc_type x);                   /* Γ*(x) */
slc_result slc_sf_gammainv_r  (bool compute_err, bool gpu, slc_type x); /* 1/Γ(x) with error estimate */
slc_type   slc_sf_gammainv    (bool gpu, slc_type x);                   /* 1/Γ(x), finite at poles */

/* Log-factorial (gsl_sf_gamma) */

slc_result slc_sf_lnfact_r (bool compute_err, int n); /* log(n!) with error estimate */
slc_type   slc_sf_lnfact   (int n);                   /* log(n!) */

/* Psi / Polygamma functions (gsl_sf_psi) */

slc_result slc_sf_psi_r       (bool compute_err, slc_type x);        /* ψ(x) digamma, x not a non-positive integer */
slc_type   slc_sf_psi         (slc_type x);                          /* ψ(x) = Γ'(x)/Γ(x) */
slc_result slc_sf_psi_1_r     (bool compute_err, slc_type x);        /* ψ₁(x) trigamma, x > 0 */
slc_type   slc_sf_psi_1       (slc_type x);                          /* ψ₁(x) = d²logΓ(x)/dx² */
slc_result slc_sf_psi_1piy_r  (bool compute_err, slc_type y);        /* Re[ψ(1+iy)] for real y */
slc_type   slc_sf_psi_1piy    (slc_type y);                          /* ψ(1+iy) real part */
slc_result slc_sf_psi_int_r   (bool compute_err, int n);             /* ψ(n) digamma at integer n, n > 0 */
slc_type   slc_sf_psi_int     (int n);                               /* ψ(n) = Γ'(n)/Γ(n) */
slc_result slc_sf_psi_1_int_r (bool compute_err, int n);             /* ψ₁(n) trigamma at integer n, n > 0 */
slc_type   slc_sf_psi_1_int   (int n);                               /* ψ₁(n) = d/dx ψ(x)|_{x=n} */
slc_result slc_sf_psi_n_r     (bool compute_err, int n, slc_type x); /* ψₙ(x) polygamma, n ≥ 0, x > 0 */
slc_type   slc_sf_psi_n       (int n, slc_type x);                   /* ψₙ(x) = dⁿ/dxⁿ ψ(x) */

/* Legendre polynomials (gsl_sf_legendre) — section 3a */

slc_result slc_sf_legendre_P1_r (bool compute_err, slc_type x); /* P₁(x) = x */
slc_type   slc_sf_legendre_P1   (slc_type x);                   /* Legendre polynomial degree 1 */
slc_result slc_sf_legendre_P2_r (bool compute_err, slc_type x); /* P₂(x) = (3x²−1)/2 */
slc_type   slc_sf_legendre_P2   (slc_type x);                   /* Legendre polynomial degree 2 */
slc_result slc_sf_legendre_P3_r (bool compute_err, slc_type x); /* P₃(x) = (5x³−3x)/2 */
slc_type   slc_sf_legendre_P3   (slc_type x);                   /* Legendre polynomial degree 3 */
slc_result slc_sf_legendre_Q0_r (bool compute_err, slc_type x); /* Q₀(x) = ½ log((1+x)/(1−x)) */
slc_type   slc_sf_legendre_Q0   (slc_type x);                   /* Legendre function 2nd kind degree 0 */
slc_result slc_sf_legendre_Q1_r (bool compute_err, slc_type x); /* Q₁(x) = x·Q₀(x)−1 */
slc_type   slc_sf_legendre_Q1   (slc_type x);                   /* Legendre function 2nd kind degree 1 */

/* Eta / Zeta functions (gsl_sf_zeta) */

slc_result slc_sf_zeta_r   (bool compute_err, slc_type s); /* ζ(s) Riemann zeta with error estimate, s ≠ 1 */
slc_type   slc_sf_zeta     (slc_type s);                   /* ζ(s) = Σ k^(−s), k=1..∞ */
slc_result slc_sf_zetam1_r (bool compute_err, slc_type s); /* ζ(s)−1 with error estimate */
slc_type   slc_sf_zetam1   (slc_type s);                   /* ζ(s)−1, accurate near s=1 */
slc_result slc_sf_eta_r    (bool compute_err, slc_type s); /* η(s) with error estimate */
slc_type   slc_sf_eta      (slc_type s);                   /* η(s) = (1−2^(1−s))·ζ(s) Dirichlet eta */
slc_result slc_sf_eta_int_r (bool compute_err, int n); /* η(n) with error estimate */
slc_type   slc_sf_eta_int   (int n);                   /* η(n) = (1−2^(1−n))·ζ(n), Dirichlet eta at integer n */
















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