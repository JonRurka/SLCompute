#ifndef _SLC_SPECFUNC_CORE_INC_
#define _SLC_SPECFUNC_CORE_INC_

/* Trigonometric functions (gsl_sf_trig) */

DEVICE_FUNC slc_type slc_sf_sin (bool gpu, slc_type x);                    /* sin(x) with error tracking */
DEVICE_FUNC slc_type slc_sf_cos (bool gpu, slc_type x);                    /* cos(x) with error tracking */
DEVICE_FUNC slc_type slc_sf_sinc (bool gpu, slc_type x);                   /* sinc(x) = sin(PI*x)/(PI*x) */
DEVICE_FUNC slc_type slc_sf_lnsinh (bool gpu, slc_type x);                 /* log(sinh(x)) */
DEVICE_FUNC slc_type slc_sf_lncosh (bool gpu, slc_type x);                 /* log(cosh(x)) */
DEVICE_FUNC slc_type slc_sf_angle_restrict_symm (bool gpu, slc_type theta); /* restrict theta to (-PI, PI] */
DEVICE_FUNC slc_type slc_sf_angle_restrict_pos (bool gpu, slc_type theta);  /* restrict theta to [0, 2*PI) */

/* Exact sin/cos at multiples of π (gsl_sf_sincos_pi) */

DEVICE_FUNC slc_type slc_sf_sin_pi (bool gpu, slc_type x); /* sin(πx), exact for integer x */
DEVICE_FUNC slc_type slc_sf_cos_pi (bool gpu, slc_type x); /* cos(πx), exact for integer x */

/* Trigonometric helpers — two outputs (gsl_sf_trig / gsl_sf_log) */

DEVICE_FUNC slc_result      slc_sf_hypot_r       (bool compute_err, bool gpu, slc_type x, slc_type y); /* √(x²+y²) with overflow protection */
DEVICE_FUNC slc_type        slc_sf_hypot         (bool gpu, slc_type x, slc_type y);
DEVICE_FUNC slc_vec2_result slc_sf_complex_log_r (bool compute_err, bool gpu, slc_type zr, slc_type zi); /* log(z) → (.x=ln|z|, .y=arg(z)); helper for complex_logsin */
DEVICE_FUNC slc_vec2_type   slc_sf_complex_log   (bool gpu, slc_type zr, slc_type zi);

/* Trigonometric — two Real Inputs → Two Outputs (gsl_sf_trig, section 3d) */

DEVICE_FUNC slc_vec2_result slc_sf_polar_to_rect_r  (bool compute_err, bool gpu, slc_type r, slc_type theta); /* (r,θ) → (.x=r·cosθ, .y=r·sinθ) */
DEVICE_FUNC slc_vec2_type   slc_sf_polar_to_rect    (bool gpu, slc_type r, slc_type theta);
DEVICE_FUNC slc_vec2_result slc_sf_rect_to_polar_r  (bool compute_err, bool gpu, slc_type x, slc_type y);    /* (x,y) → (.x=√(x²+y²), .y=atan2(y,x)) */
DEVICE_FUNC slc_vec2_type   slc_sf_rect_to_polar    (bool gpu, slc_type x, slc_type y);
DEVICE_FUNC slc_vec2_result slc_sf_complex_sin_r    (bool compute_err, bool gpu, slc_type zr, slc_type zi);  /* sin(z) → (.x=Re, .y=Im) */
DEVICE_FUNC slc_vec2_type   slc_sf_complex_sin      (bool gpu, slc_type zr, slc_type zi);
DEVICE_FUNC slc_vec2_result slc_sf_complex_cos_r    (bool compute_err, bool gpu, slc_type zr, slc_type zi);  /* cos(z) → (.x=Re, .y=Im) */
DEVICE_FUNC slc_vec2_type   slc_sf_complex_cos      (bool gpu, slc_type zr, slc_type zi);
DEVICE_FUNC slc_vec2_result slc_sf_complex_logsin_r (bool compute_err, bool gpu, slc_type zr, slc_type zi);  /* log(sin(z)) → (.x=Re, .y=Im) */
DEVICE_FUNC slc_vec2_type   slc_sf_complex_logsin   (bool gpu, slc_type zr, slc_type zi);

/* Exponential functions (gsl_sf_exp) */

DEVICE_FUNC slc_type   slc_sf_exp          (slc_type x);                            /* e^x */
DEVICE_FUNC slc_type   slc_sf_expm1        (bool gpu, slc_type x);                  /* e^x - 1, accurate for small x */
DEVICE_FUNC slc_result slc_sf_exp_mult_r   (bool compute_err, slc_type x, slc_type y); /* y·eˣ with overflow handling */
DEVICE_FUNC slc_type   slc_sf_exp_mult     (slc_type x, slc_type y);                /* y·eˣ with overflow handling */
DEVICE_FUNC slc_type   slc_sf_exprel       (bool gpu, slc_type x);                  /* (e^x - 1)/x, accurate near x=0 */
DEVICE_FUNC slc_type   slc_sf_exprel_2     (bool gpu, slc_type x);                  /* 2(e^x - 1 - x)/x^2 */
DEVICE_FUNC slc_result slc_sf_exprel_n_r   (bool compute_err, int n, slc_type x);   /* n!(eˣ − Σxᵏ/k!)/xⁿ with error estimate */
DEVICE_FUNC slc_type   slc_sf_exprel_n     (int n, slc_type x);                     /* n!(eˣ − Σxᵏ/k!)/xⁿ via CF or asymptotic */

/* Power integer (gsl_sf_pow_int) */

DEVICE_FUNC slc_result slc_sf_pow_int_r (bool compute_err, slc_type x, int n); /* xⁿ with error estimate */
DEVICE_FUNC slc_type   slc_sf_pow_int   (slc_type x, int n);                   /* xⁿ via repeated squaring, O(log n) */

/* Elementary functions (gsl_sf_elementary) */

DEVICE_FUNC slc_result slc_sf_multiply_r     (bool compute_err, slc_type x, slc_type y);                              /* x·y with overflow/underflow guard */
DEVICE_FUNC slc_type   slc_sf_multiply       (slc_type x, slc_type y);                                               /* x·y, no error */
DEVICE_FUNC slc_result slc_sf_multiply_err_r (bool compute_err, slc_type x, slc_type dx, slc_type y, slc_type dy);   /* (x±dx)·(y±dy) with propagated error */
DEVICE_FUNC slc_type   slc_sf_multiply_err   (slc_type x, slc_type dx, slc_type y, slc_type dy);                     /* value only */

/* Logarithm functions (gsl_sf_log) */

DEVICE_FUNC slc_result slc_sf_log_r       (bool compute_err, slc_type x);  /* log(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_log         (slc_type x);                    /* log(x) */
DEVICE_FUNC slc_result slc_sf_log_abs_r   (bool compute_err, slc_type x);  /* log|x| with error estimate */
DEVICE_FUNC slc_type   slc_sf_log_abs     (slc_type x);                    /* log|x| */
DEVICE_FUNC slc_type slc_sf_log_1plusx    (bool gpu, slc_type x);          /* log(1+x), accurate near x=0 */
DEVICE_FUNC slc_type slc_sf_log_1plusx_mx (bool gpu, slc_type x);          /* log(1+x) - x */

/* Error functions (gsl_sf_erf) */

DEVICE_FUNC slc_type slc_sf_erfc      (bool gpu, slc_type x);              /* erfc(x) = 1 - erf(x), stable for large x */
DEVICE_FUNC slc_type slc_sf_log_erfc  (bool gpu, slc_type x);              /* log(erfc(x)) */
DEVICE_FUNC slc_type slc_sf_erf       (bool gpu, slc_type x);              /* erf(x) = (2/sqrt(pi)) * integral_0^x exp(-t^2) dt */
DEVICE_FUNC slc_type slc_sf_erf_Z     (slc_type x);                        /* Z(x) = exp(-x^2/2) / sqrt(2*pi), normal PDF */
DEVICE_FUNC slc_type slc_sf_erf_Q     (bool gpu, slc_type x);              /* Q(x) = P(X > x) for X~N(0,1), normal tail */
DEVICE_FUNC slc_type slc_sf_hazard    (bool gpu, slc_type x);              /* H(x) = Z(x)/Q(x), inverse Mills ratio */

/* Dawson integral (gsl_sf_dawson) */

DEVICE_FUNC slc_result slc_sf_dawson_r (bool compute_err, slc_type x); /* Daw(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_dawson   (slc_type x);                   /* Daw(x) = e^(−x²) ∫₀ˣ e^(t²) dt */

/* Exponential integrals (gsl_sf_expint) */

DEVICE_FUNC slc_result slc_sf_expint_E1_r         (bool compute_err, slc_type x);        /* E₁(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_expint_E1           (slc_type x);                          /* E₁(x) = ∫ₓ∞ e^(−t)/t dt, x≠0 */
DEVICE_FUNC slc_result slc_sf_expint_E2_r         (bool compute_err, slc_type x);        /* E₂(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_expint_E2           (slc_type x);                          /* E₂(x) = ∫₁∞ e^(−xt)/t² dt, x≠0 */
DEVICE_FUNC slc_result slc_sf_expint_En_r         (bool compute_err, int n, slc_type x); /* Eₙ(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_expint_En           (int n, slc_type x);                   /* Eₙ(x) = ∫₁∞ e^(−xt)/tⁿ dt, x≠0 */
DEVICE_FUNC slc_result slc_sf_expint_E1_scaled_r  (bool compute_err, slc_type x);        /* eˣ·E₁(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_expint_E1_scaled    (slc_type x);                          /* eˣ·E₁(x), x≠0 */
DEVICE_FUNC slc_result slc_sf_expint_E2_scaled_r  (bool compute_err, slc_type x);        /* eˣ·E₂(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_expint_E2_scaled    (slc_type x);                          /* eˣ·E₂(x), x≠0 */
DEVICE_FUNC slc_result slc_sf_expint_En_scaled_r  (bool compute_err, int n, slc_type x); /* eˣ·Eₙ(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_expint_En_scaled    (int n, slc_type x);                   /* eˣ·Eₙ(x), x≠0 */
DEVICE_FUNC slc_result slc_sf_expint_Ei_r        (bool compute_err, slc_type x); /* Ei(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_expint_Ei          (slc_type x);                   /* Ei(x) = PV∫₋∞ˣ eᵗ/t dt, x≠0 */
DEVICE_FUNC slc_result slc_sf_expint_Ei_scaled_r (bool compute_err, slc_type x); /* e^(−x)·Ei(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_expint_Ei_scaled   (slc_type x);                   /* e^(−x)·Ei(x), x≠0 */
DEVICE_FUNC slc_result slc_sf_Shi_r              (bool compute_err, slc_type x); /* Shi(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_Shi                (slc_type x);                   /* Shi(x) = ∫₀ˣ sinh(t)/t dt */
DEVICE_FUNC slc_result slc_sf_Chi_r              (bool compute_err, slc_type x); /* Chi(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_Chi                (slc_type x);                   /* Chi(x) = γ_E + log(x) + ∫₀ˣ (cosh(t)−1)/t dt, x≠0 */
DEVICE_FUNC slc_result slc_sf_expint_3_r         (bool compute_err, slc_type x); /* Ei₃(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_expint_3           (slc_type x);                   /* Ei₃(x) = ∫₀ˣ e^(−t³) dt, x≥0 */
DEVICE_FUNC slc_result slc_sf_Si_r               (bool compute_err, slc_type x); /* Si(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_Si                 (slc_type x);                   /* Si(x) = ∫₀ˣ sin(t)/t dt */
DEVICE_FUNC slc_result slc_sf_Ci_r               (bool compute_err, slc_type x); /* Ci(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_Ci                 (slc_type x);                   /* Ci(x) = −∫ₓ∞ cos(t)/t dt, x>0 */
DEVICE_FUNC slc_result slc_sf_atanint_r          (bool compute_err, slc_type x); /* AtanInt(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_atanint            (slc_type x);                   /* AtanInt(x) = ∫₀ˣ arctan(t)/t dt */

/* Clausen integral (gsl_sf_clausen) */

DEVICE_FUNC slc_result slc_sf_clausen_r (bool compute_err, slc_type x); /* Cl₂(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_clausen   (slc_type x);                   /* Cl₂(x) = −∫₀ˣ log|2 sin(t/2)| dt */

/* Dilogarithm (gsl_sf_dilog) */

DEVICE_FUNC slc_result      slc_sf_dilog_r          (bool compute_err, slc_type x);                    /* Li₂(x) with error estimate */
DEVICE_FUNC slc_type        slc_sf_dilog            (slc_type x);                                      /* Li₂(x) = −∫₀ˣ log(1−s)/s ds */
DEVICE_FUNC slc_vec2_result slc_sf_complex_dilog_r  (bool compute_err, slc_type r, slc_type theta);    /* Li₂(r·e^iθ) → (.x=Re, .y=Im) */
DEVICE_FUNC slc_vec2_type   slc_sf_complex_dilog    (slc_type r, slc_type theta);                      /* Li₂(r·e^iθ) complex dilogarithm */

/* Lambert W functions (gsl_sf_lambert) */

DEVICE_FUNC slc_result slc_sf_lambert_W0_r  (bool compute_err, slc_type x); /* W₀(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_lambert_W0    (slc_type x);                   /* W₀(x): principal branch of W·eᵂ=x, x ≥ −1/e */
DEVICE_FUNC slc_result slc_sf_lambert_Wm1_r (bool compute_err, slc_type x); /* W₋₁(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_lambert_Wm1   (slc_type x);                   /* W₋₁(x): secondary real branch, −1/e ≤ x < 0 */

/* Synchrotron functions (gsl_sf_synchrotron) */

DEVICE_FUNC slc_result slc_sf_synchrotron_1_r (bool compute_err, slc_type x); /* x·∫ₓ∞ K_{5/3}(t) dt with error estimate */
DEVICE_FUNC slc_type   slc_sf_synchrotron_1   (slc_type x);                   /* x·∫ₓ∞ K_{5/3}(t) dt, first synchrotron function */
DEVICE_FUNC slc_result slc_sf_synchrotron_2_r (bool compute_err, slc_type x); /* x·K_{2/3}(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_synchrotron_2   (slc_type x);                   /* x·K_{2/3}(x), second synchrotron function */

/* Airy functions (gsl_sf_airy) */

DEVICE_FUNC slc_result slc_sf_airy_Ai_r       (bool compute_err, slc_type x); /* Ai(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_airy_Ai         (slc_type x);                   /* Ai(x), Airy function of the first kind */
DEVICE_FUNC slc_result slc_sf_airy_Ai_deriv_r (bool compute_err, slc_type x); /* Ai'(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_airy_Ai_deriv   (slc_type x);                   /* Ai'(x) */
DEVICE_FUNC slc_result slc_sf_airy_Bi_r       (bool compute_err, slc_type x); /* Bi(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_airy_Bi         (slc_type x);                   /* Bi(x), Airy function of the second kind */
DEVICE_FUNC slc_result slc_sf_airy_Bi_deriv_r (bool compute_err, slc_type x); /* Bi'(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_airy_Bi_deriv   (slc_type x);                   /* Bi'(x) */
DEVICE_FUNC slc_result slc_sf_airy_Ai_scaled_r(bool compute_err, slc_type x); /* Ai(x)·e^(2/3·x^(3/2)) scaled with error estimate */
DEVICE_FUNC slc_type   slc_sf_airy_Ai_scaled  (slc_type x);                   /* Ai(x) scaled */
DEVICE_FUNC slc_result slc_sf_airy_Bi_scaled_r(bool compute_err, slc_type x); /* Bi(x) scaled with error estimate */
DEVICE_FUNC slc_type   slc_sf_airy_Bi_scaled  (slc_type x);                   /* Bi(x) scaled */
DEVICE_FUNC slc_result slc_sf_airy_Ai_deriv_scaled_r(bool compute_err, slc_type x); /* Ai'(x)·e^(2/3·x^(3/2)) scaled with error estimate */
DEVICE_FUNC slc_type   slc_sf_airy_Ai_deriv_scaled  (slc_type x);                   /* Ai'(x) scaled */
DEVICE_FUNC slc_result slc_sf_airy_Bi_deriv_scaled_r(bool compute_err, slc_type x); /* Bi'(x)·e^(-2/3·x^(3/2)) scaled with error estimate */
DEVICE_FUNC slc_type   slc_sf_airy_Bi_deriv_scaled  (slc_type x);                   /* Bi'(x) scaled */
DEVICE_FUNC slc_result slc_sf_airy_zero_Ai_r  (bool compute_err, slc_uint_type s); /* s-th zero of Ai(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_airy_zero_Ai    (slc_uint_type s);              /* s-th zero of Ai(x) */
DEVICE_FUNC slc_result slc_sf_airy_zero_Bi_r  (bool compute_err, slc_uint_type s); /* s-th zero of Bi(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_airy_zero_Bi    (slc_uint_type s);              /* s-th zero of Bi(x) */

/* Bessel functions (gsl_sf_bessel) */

DEVICE_FUNC slc_type slc_sf_bessel_J0        (slc_type x);                /* J₀(x) regular cylindrical Bessel */
DEVICE_FUNC slc_type slc_sf_bessel_J1        (slc_type x);                /* J₁(x) */
DEVICE_FUNC slc_type slc_sf_bessel_Y0        (slc_type x);                /* Y₀(x) irregular cylindrical Bessel */
DEVICE_FUNC slc_type slc_sf_bessel_Y1        (slc_type x);                /* Y₁(x) */
DEVICE_FUNC slc_type slc_sf_bessel_I0        (slc_type x);                /* I₀(x) modified cylindrical Bessel, regular */
DEVICE_FUNC slc_type slc_sf_bessel_I1        (slc_type x);                /* I₁(x) */
DEVICE_FUNC slc_type slc_sf_bessel_K0        (slc_type x);                /* K₀(x) modified cylindrical Bessel, irregular */
DEVICE_FUNC slc_type slc_sf_bessel_K1        (slc_type x);                /* K₁(x) */
DEVICE_FUNC slc_type slc_sf_bessel_I0_scaled (slc_type x);                /* e^(-|x|)·I₀(x) */
DEVICE_FUNC slc_type slc_sf_bessel_I1_scaled (slc_type x);                /* e^(-|x|)·I₁(x) */
DEVICE_FUNC slc_type slc_sf_bessel_K0_scaled (slc_type x);                /* e^x·K₀(x) */
DEVICE_FUNC slc_type slc_sf_bessel_K1_scaled (slc_type x);                /* e^x·K₁(x) */
DEVICE_FUNC slc_type slc_sf_bessel_j0        (slc_type x);                /* j₀(x) = sin(x)/x, spherical Bessel */
DEVICE_FUNC slc_type slc_sf_bessel_j1        (slc_type x);                /* j₁(x) = sin(x)/x² - cos(x)/x */
DEVICE_FUNC slc_type slc_sf_bessel_y0        (slc_type x);                /* y₀(x) irregular spherical Bessel */
DEVICE_FUNC slc_type slc_sf_bessel_y1        (slc_type x);                /* y₁(x) */

/* Bessel function zeros (gsl_sf_bessel) — section 3b */

DEVICE_FUNC slc_result slc_sf_bessel_zero_J0_r (bool compute_err, slc_uint_type s); /* s-th zero of J₀ with error estimate */
DEVICE_FUNC slc_type   slc_sf_bessel_zero_J0   (slc_uint_type s);                   /* s-th positive zero of J₀(x) */
DEVICE_FUNC slc_result slc_sf_bessel_zero_J1_r (bool compute_err, slc_uint_type s); /* s-th zero of J₁ with error estimate */
DEVICE_FUNC slc_type   slc_sf_bessel_zero_J1   (slc_uint_type s);                   /* s-th positive zero of J₁(x) */

/* Integer-order and two-parameter Bessel functions (gsl_sf_bessel) — section 3c */
DEVICE_FUNC slc_result slc_sf_bessel_Jn_r        (bool compute_err, int n, slc_type x); /* Jₙ(x) order-n cylindrical Bessel */
DEVICE_FUNC slc_type   slc_sf_bessel_Jn          (int n, slc_type x);
DEVICE_FUNC slc_result slc_sf_bessel_Yn_r        (bool compute_err, int n, slc_type x); /* Yₙ(x) */
DEVICE_FUNC slc_type   slc_sf_bessel_Yn          (int n, slc_type x);
DEVICE_FUNC slc_result slc_sf_bessel_In_r        (bool compute_err, int n, slc_type x); /* Iₙ(x) modified cylindrical Bessel */
DEVICE_FUNC slc_type   slc_sf_bessel_In          (int n, slc_type x);
DEVICE_FUNC slc_result slc_sf_bessel_Kn_r        (bool compute_err, int n, slc_type x); /* Kₙ(x) */
DEVICE_FUNC slc_type   slc_sf_bessel_Kn          (int n, slc_type x);
DEVICE_FUNC slc_result slc_sf_bessel_In_scaled_r (bool compute_err, int n, slc_type x); /* e^(-|x|)·Iₙ(x) */
DEVICE_FUNC slc_type   slc_sf_bessel_In_scaled   (int n, slc_type x);
DEVICE_FUNC slc_result slc_sf_bessel_jl_r        (bool compute_err, int l, slc_type x); /* jₗ(x) spherical Bessel order l */
DEVICE_FUNC slc_type   slc_sf_bessel_jl          (int l, slc_type x);
DEVICE_FUNC slc_result slc_sf_bessel_yl_r        (bool compute_err, int l, slc_type x); /* yₗ(x) spherical Bessel irregular */
DEVICE_FUNC slc_type   slc_sf_bessel_yl          (int l, slc_type x);
DEVICE_FUNC slc_result slc_sf_bessel_il_scaled_r (bool compute_err, int l, slc_type x); /* scaled modified spherical iₗ */
DEVICE_FUNC slc_type   slc_sf_bessel_il_scaled   (int l, slc_type x);
DEVICE_FUNC slc_result slc_sf_bessel_kl_scaled_r (bool compute_err, int l, slc_type x); /* scaled modified spherical kₗ */
DEVICE_FUNC slc_type   slc_sf_bessel_kl_scaled   (int l, slc_type x);
DEVICE_FUNC slc_result slc_sf_bessel_zero_Jnu_r  (bool compute_err, slc_type nu, slc_uint_type s); /* s-th zero of Jᵥ for real order ν */
DEVICE_FUNC slc_type   slc_sf_bessel_zero_Jnu    (slc_type nu, slc_uint_type s);
DEVICE_FUNC slc_result slc_sf_bessel_Jnu_r       (bool compute_err, slc_type nu, slc_type x);     /* Jᵥ(x) real-order Bessel first kind */
DEVICE_FUNC slc_type   slc_sf_bessel_Jnu         (slc_type nu, slc_type x);
DEVICE_FUNC slc_result slc_sf_bessel_Inu_r       (bool compute_err, slc_type nu, slc_type x);     /* Iᵥ(x) real-order modified Bessel */
DEVICE_FUNC slc_type   slc_sf_bessel_Inu         (slc_type nu, slc_type x);

/* Transport functions (gsl_sf_transport) */

DEVICE_FUNC slc_result slc_sf_transport_2_r (bool compute_err, slc_type x); /* J(2,x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_transport_2   (slc_type x);                   /* J(2,x) = ∫₀ˣ t²eᵗ/(eᵗ−1)² dt */
DEVICE_FUNC slc_result slc_sf_transport_3_r (bool compute_err, slc_type x); /* J(3,x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_transport_3   (slc_type x);                   /* J(3,x) */
DEVICE_FUNC slc_result slc_sf_transport_4_r (bool compute_err, slc_type x); /* J(4,x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_transport_4   (slc_type x);                   /* J(4,x) */
DEVICE_FUNC slc_result slc_sf_transport_5_r (bool compute_err, slc_type x); /* J(5,x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_transport_5   (slc_type x);                   /* J(5,x) */

/* Debye functions (gsl_sf_debye) */

DEVICE_FUNC slc_result slc_sf_debye_1_r (bool compute_err, slc_type x); /* D(1,x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_debye_1   (slc_type x);                   /* D(1,x) = (1/x)∫₀ˣ t/(eᵗ−1) dt */
DEVICE_FUNC slc_result slc_sf_debye_2_r (bool compute_err, slc_type x); /* D(2,x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_debye_2   (slc_type x);                   /* D(2,x) = (2/x²)∫₀ˣ t²/(eᵗ−1) dt */
DEVICE_FUNC slc_result slc_sf_debye_3_r (bool compute_err, slc_type x); /* D(3,x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_debye_3   (slc_type x);                   /* D(3,x) = (3/x³)∫₀ˣ t³/(eᵗ−1) dt */
DEVICE_FUNC slc_result slc_sf_debye_4_r (bool compute_err, slc_type x); /* D(4,x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_debye_4   (slc_type x);                   /* D(4,x) = (4/x⁴)∫₀ˣ t⁴/(eᵗ−1) dt */
DEVICE_FUNC slc_result slc_sf_debye_5_r (bool compute_err, slc_type x); /* D(5,x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_debye_5   (slc_type x);                   /* D(5,x) = (5/x⁵)∫₀ˣ t⁵/(eᵗ−1) dt */
DEVICE_FUNC slc_result slc_sf_debye_6_r (bool compute_err, slc_type x); /* D(6,x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_debye_6   (slc_type x);                   /* D(6,x) = (6/x⁶)∫₀ˣ t⁶/(eᵗ−1) dt */

/* Fermi-Dirac functions (gsl_sf_fermi_dirac) */

DEVICE_FUNC slc_result slc_sf_fermi_dirac_m1_r    (bool compute_err, slc_type x); /* F₋₁(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_fermi_dirac_m1      (slc_type x);                   /* F₋₁(x) = eˣ/(1+eˣ) */
DEVICE_FUNC slc_result slc_sf_fermi_dirac_0_r     (bool compute_err, slc_type x); /* F₀(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_fermi_dirac_0       (slc_type x);                   /* F₀(x) = log(1+eˣ) */
DEVICE_FUNC slc_result slc_sf_fermi_dirac_1_r     (bool compute_err, slc_type x); /* F₁(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_fermi_dirac_1       (slc_type x);                   /* F₁(x) = ∫₀^∞ t/(eᵗ⁻ˣ+1) dt */
DEVICE_FUNC slc_result slc_sf_fermi_dirac_2_r     (bool compute_err, slc_type x); /* F₂(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_fermi_dirac_2       (slc_type x);                   /* F₂(x) = (1/2)∫₀^∞ t²/(eᵗ⁻ˣ+1) dt */
DEVICE_FUNC slc_result slc_sf_fermi_dirac_mhalf_r (bool compute_err, slc_type x); /* F₋½(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_fermi_dirac_mhalf   (slc_type x);                   /* F₋½(x) */
DEVICE_FUNC slc_result slc_sf_fermi_dirac_half_r  (bool compute_err, slc_type x); /* F½(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_fermi_dirac_half    (slc_type x);                   /* F½(x) */
DEVICE_FUNC slc_result slc_sf_fermi_dirac_3half_r (bool compute_err, slc_type x);           /* F³/₂(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_fermi_dirac_3half   (slc_type x);                             /* F³/₂(x) */
DEVICE_FUNC slc_result slc_sf_fermi_dirac_int_r   (bool compute_err, int j, slc_type x);    /* Fⱼ(x) general integer order with error estimate */
DEVICE_FUNC slc_type   slc_sf_fermi_dirac_int     (int j, slc_type x);                      /* Fⱼ(x) = (1/Γ(j+1))∫₀^∞ tʲ/(eᵗ⁻ˣ+1) dt */
DEVICE_FUNC slc_result slc_sf_fermi_dirac_inc_0_r (bool compute_err, slc_type x, slc_type b); /* F₀^inc(x,b) incomplete F-D with error estimate */
DEVICE_FUNC slc_type   slc_sf_fermi_dirac_inc_0   (slc_type x, slc_type b);                 /* F₀^inc(x,b) = log(1+e^(b−x)) − (b−x), b≥0 */

/* Gamma functions (gsl_sf_gamma) — section 3a */

DEVICE_FUNC slc_result slc_sf_lngamma_r   (bool compute_err, bool gpu, slc_type x); /* ln|Γ(x)| with error estimate */
DEVICE_FUNC slc_type   slc_sf_lngamma     (bool gpu, slc_type x);                   /* ln|Γ(x)|, x not a negative integer */
DEVICE_FUNC slc_result slc_sf_gamma_r     (bool compute_err, bool gpu, slc_type x); /* Γ(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_gamma       (bool gpu, slc_type x);                   /* Γ(x) */
DEVICE_FUNC slc_result slc_sf_gammastar_r (bool compute_err, bool gpu, slc_type x); /* Γ*(x) = Γ(x)/(√(2π) x^(x−½) e^(−x)), x > 0 */
DEVICE_FUNC slc_type   slc_sf_gammastar   (bool gpu, slc_type x);                   /* Γ*(x) */
DEVICE_FUNC slc_result slc_sf_gammainv_r  (bool compute_err, bool gpu, slc_type x); /* 1/Γ(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_gammainv    (bool gpu, slc_type x);                   /* 1/Γ(x), finite at poles */

/* Factorial / log-factorial (gsl_sf_gamma) — section 3b */

DEVICE_FUNC slc_result slc_sf_fact_r         (bool compute_err, slc_uint_type n); /* n! with error estimate */
DEVICE_FUNC slc_type   slc_sf_fact           (slc_uint_type n);                   /* n! */
DEVICE_FUNC slc_result slc_sf_doublefact_r   (bool compute_err, slc_uint_type n); /* n!! with error estimate */
DEVICE_FUNC slc_type   slc_sf_doublefact     (slc_uint_type n);                   /* n!! */
DEVICE_FUNC slc_result slc_sf_lnfact_r       (bool compute_err, slc_uint_type n); /* log(n!) with error estimate */
DEVICE_FUNC slc_type   slc_sf_lnfact         (slc_uint_type n);                   /* log(n!) */
DEVICE_FUNC slc_result slc_sf_lndoublefact_r (bool compute_err, slc_uint_type n); /* log(n!!) with error estimate */
DEVICE_FUNC slc_type   slc_sf_lndoublefact   (slc_uint_type n);                   /* log(n!!) */

/* Gamma — two-input (gsl_sf_gamma) — section 3c */

slc_vec2_result slc_sf_lngamma_sgn_r     (bool compute_err, slc_type x); /* .val.x = ln|Γ(x)|, .val.y = sign(Γ(x)), .err.x = err on lngamma */
slc_vec2_type   slc_sf_lngamma_sgn       (slc_type x);                  /* .x = ln|Γ(x)|, .y = sign(Γ(x)) */
DEVICE_FUNC slc_vec2_type slc_sf_lngamma_complex (slc_type zR, slc_type zI); /* .x = ln|Γ(zR+i·zI)|, .y = arg(Γ(zR+i·zI)) */
DEVICE_FUNC slc_result slc_sf_lnbeta_r      (bool compute_err, slc_type a, slc_type b); /* log B(a,b) */
DEVICE_FUNC slc_type   slc_sf_lnbeta        (slc_type a, slc_type b);
DEVICE_FUNC slc_result slc_sf_beta_r        (bool compute_err, slc_type a, slc_type b); /* B(a,b) = Γ(a)Γ(b)/Γ(a+b) */
DEVICE_FUNC slc_type   slc_sf_beta          (slc_type a, slc_type b);
DEVICE_FUNC slc_result slc_sf_lnpoch_r      (bool compute_err, slc_type a, slc_type x); /* log|(a)_x| */
DEVICE_FUNC slc_type   slc_sf_lnpoch        (slc_type a, slc_type x);
DEVICE_FUNC slc_result slc_sf_poch_r        (bool compute_err, slc_type a, slc_type x); /* (a)_x = Γ(a+x)/Γ(a) Pochhammer */
DEVICE_FUNC slc_type   slc_sf_poch          (slc_type a, slc_type x);
DEVICE_FUNC slc_result slc_sf_pochrel_r     (bool compute_err, slc_type a, slc_type x); /* ((a)_x − 1)/x */
DEVICE_FUNC slc_type   slc_sf_pochrel       (slc_type a, slc_type x);
DEVICE_FUNC slc_result slc_sf_gamma_inc_r   (bool compute_err, slc_type a, slc_type x); /* Γ(a,x) upper incomplete gamma */
DEVICE_FUNC slc_type   slc_sf_gamma_inc     (slc_type a, slc_type x);
DEVICE_FUNC slc_result slc_sf_gamma_inc_Q_r (bool compute_err, slc_type a, slc_type x); /* Q(a,x) = Γ(a,x)/Γ(a) regularized upper */
DEVICE_FUNC slc_type   slc_sf_gamma_inc_Q   (slc_type a, slc_type x);
DEVICE_FUNC slc_result slc_sf_gamma_inc_P_r (bool compute_err, slc_type a, slc_type x); /* P(a,x) = 1−Q(a,x) regularized lower */
DEVICE_FUNC slc_type   slc_sf_gamma_inc_P   (slc_type a, slc_type x);

/* Binomial coefficients (gsl_sf_gamma) — section 3c (two uint inputs) */

DEVICE_FUNC slc_result slc_sf_lnchoose_r (bool compute_err, slc_uint_type n, slc_uint_type m); /* log C(n,m) with error estimate */
DEVICE_FUNC slc_type   slc_sf_lnchoose   (slc_uint_type n, slc_uint_type m);                   /* log C(n,m) = lnfact(n)−lnfact(m)−lnfact(n−m) */
DEVICE_FUNC slc_result slc_sf_choose_r   (bool compute_err, slc_uint_type n, slc_uint_type m); /* C(n,m) = n!/(m!(n−m)!) with error estimate */
DEVICE_FUNC slc_type   slc_sf_choose     (slc_uint_type n, slc_uint_type m);                   /* C(n,m) = n!/(m!(n−m)!) */

/* Psi / Polygamma functions (gsl_sf_psi) */

DEVICE_FUNC slc_result slc_sf_psi_r       (bool compute_err, slc_type x);        /* ψ(x) digamma, x not a non-positive integer */
DEVICE_FUNC slc_type   slc_sf_psi         (slc_type x);                          /* ψ(x) = Γ'(x)/Γ(x) */
DEVICE_FUNC slc_result slc_sf_psi_1_r     (bool compute_err, slc_type x);        /* ψ₁(x) trigamma, x > 0 */
DEVICE_FUNC slc_type   slc_sf_psi_1       (slc_type x);                          /* ψ₁(x) = d²logΓ(x)/dx² */
DEVICE_FUNC slc_result slc_sf_psi_1piy_r  (bool compute_err, slc_type y);        /* Re[ψ(1+iy)] for real y */
DEVICE_FUNC slc_type   slc_sf_psi_1piy    (slc_type y);                          /* ψ(1+iy) real part */
DEVICE_FUNC slc_result slc_sf_psi_int_r   (bool compute_err, slc_int_type n);             /* ψ(n) digamma at integer n, n > 0 */
DEVICE_FUNC slc_type   slc_sf_psi_int     (slc_int_type n);                               /* ψ(n) = Γ'(n)/Γ(n) */
DEVICE_FUNC slc_result slc_sf_psi_1_int_r (bool compute_err, slc_int_type n);             /* ψ₁(n) trigamma at integer n, n > 0 */
DEVICE_FUNC slc_type   slc_sf_psi_1_int   (slc_int_type n);                               /* ψ₁(n) = d/dx ψ(x)|_{x=n} */
DEVICE_FUNC slc_result slc_sf_psi_n_r     (bool compute_err, slc_int_type n, slc_type x); /* ψₙ(x) polygamma, n ≥ 0, x > 0 */
DEVICE_FUNC slc_type   slc_sf_psi_n       (slc_int_type n, slc_type x);                   /* ψₙ(x) = dⁿ/dxⁿ ψ(x) */

/* Legendre polynomials (gsl_sf_legendre) — section 3a */

DEVICE_FUNC slc_result slc_sf_legendre_P1_r (bool compute_err, slc_type x); /* P₁(x) = x */
DEVICE_FUNC slc_type   slc_sf_legendre_P1   (slc_type x);                   /* Legendre polynomial degree 1 */
DEVICE_FUNC slc_result slc_sf_legendre_P2_r (bool compute_err, slc_type x); /* P₂(x) = (3x²−1)/2 */
DEVICE_FUNC slc_type   slc_sf_legendre_P2   (slc_type x);                   /* Legendre polynomial degree 2 */
DEVICE_FUNC slc_result slc_sf_legendre_P3_r (bool compute_err, slc_type x); /* P₃(x) = (5x³−3x)/2 */
DEVICE_FUNC slc_type   slc_sf_legendre_P3   (slc_type x);                   /* Legendre polynomial degree 3 */
DEVICE_FUNC slc_result slc_sf_legendre_Pl_r (bool compute_err, int l, slc_type x); /* Pₗ(x) order-l Legendre polynomial, |x|≤1, with error estimate */
DEVICE_FUNC slc_type   slc_sf_legendre_Pl   (int l, slc_type x);                   /* Pₗ(x) via Bonnet recurrence; asymptotic for l≥100000 */
DEVICE_FUNC slc_result slc_sf_legendre_Q0_r (bool compute_err, slc_type x); /* Q₀(x) = ½ log((1+x)/(1−x)) */
DEVICE_FUNC slc_type   slc_sf_legendre_Q0   (slc_type x);                   /* Legendre function 2nd kind degree 0 */
DEVICE_FUNC slc_result slc_sf_legendre_Q1_r (bool compute_err, slc_type x); /* Q₁(x) = x·Q₀(x)−1 */
DEVICE_FUNC slc_type   slc_sf_legendre_Q1   (slc_type x);                   /* Legendre function 2nd kind degree 1 */
DEVICE_FUNC slc_result slc_sf_legendre_Ql_r (bool compute_err, int l, slc_type x); /* Qₗ(x) order-l Legendre function 2nd kind, x≠±1, with error estimate */
DEVICE_FUNC slc_type   slc_sf_legendre_Ql   (int l, slc_type x);                   /* Qₗ(x) via forward recurrence (|x|<1) or backward+CF1 (x>1) */

/* Eta / Zeta functions (gsl_sf_zeta) */

DEVICE_FUNC slc_result slc_sf_zeta_r   (bool compute_err, slc_type s); /* ζ(s) Riemann zeta with error estimate, s ≠ 1 */
DEVICE_FUNC slc_type   slc_sf_zeta     (slc_type s);                   /* ζ(s) = Σ k^(−s), k=1..∞ */
DEVICE_FUNC slc_result slc_sf_zetam1_r (bool compute_err, slc_type s); /* ζ(s)−1 with error estimate */
DEVICE_FUNC slc_type   slc_sf_zetam1   (slc_type s);                   /* ζ(s)−1, accurate near s=1 */
DEVICE_FUNC slc_result slc_sf_eta_r    (bool compute_err, slc_type s); /* η(s) with error estimate */
DEVICE_FUNC slc_type   slc_sf_eta      (slc_type s);                   /* η(s) = (1−2^(1−s))·ζ(s) Dirichlet eta */
DEVICE_FUNC slc_result slc_sf_eta_int_r    (bool compute_err, slc_int_type n); /* η(n) with error estimate */
DEVICE_FUNC slc_type   slc_sf_eta_int      (slc_int_type n);                   /* η(n) = (1−2^(1−n))·ζ(n), Dirichlet eta at integer n */
DEVICE_FUNC slc_result slc_sf_zeta_int_r   (bool compute_err, slc_int_type n); /* ζ(n) with error estimate */
DEVICE_FUNC slc_type   slc_sf_zeta_int     (slc_int_type n);                   /* ζ(n) for integer n */
DEVICE_FUNC slc_result slc_sf_zetam1_int_r (bool compute_err, slc_int_type n); /* ζ(n)−1 with error estimate */
DEVICE_FUNC slc_type   slc_sf_zetam1_int   (slc_int_type n);                   /* ζ(n)−1 for integer n */
DEVICE_FUNC slc_result slc_sf_hzeta_r      (bool compute_err, slc_type s, slc_type q); /* ζ(s,q) Hurwitz zeta with error estimate */
DEVICE_FUNC slc_type   slc_sf_hzeta        (slc_type s, slc_type q);                   /* ζ(s,q) = Σ(k+q)^(−s), k=0..∞, s>1, q>0 */

/* Hermite polynomials (gsl_sf_hermite) — section 3b */

DEVICE_FUNC slc_result slc_sf_hermite_r      (bool compute_err, slc_int_type n, slc_type x); /* Hₙ(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_hermite        (slc_int_type n, slc_type x);                   /* Hₙ(x) physicists' Hermite polynomial */
DEVICE_FUNC slc_result slc_sf_hermite_prob_r (bool compute_err, slc_int_type n, slc_type x); /* Heₙ(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_hermite_prob   (slc_int_type n, slc_type x);                   /* Heₙ(x) probabilists' Hermite polynomial */

/* Gegenbauer polynomials (gsl_sf_gegenbauer) — section 3c */

DEVICE_FUNC slc_result slc_sf_gegenpoly_1_r (bool compute_err, slc_type lambda, slc_type x); /* C₁^λ(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_gegenpoly_1   (slc_type lambda, slc_type x);                   /* C₁^λ(x) = 2λx  (λ=0: 2x) */
DEVICE_FUNC slc_result slc_sf_gegenpoly_2_r (bool compute_err, slc_type lambda, slc_type x); /* C₂^λ(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_gegenpoly_2   (slc_type lambda, slc_type x);                   /* C₂^λ(x) = λ(−1+2(1+λ)x²)  (λ=0: 2x²−1) */
DEVICE_FUNC slc_result slc_sf_gegenpoly_3_r (bool compute_err, slc_type lambda, slc_type x); /* C₃^λ(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_gegenpoly_3   (slc_type lambda, slc_type x);                   /* C₃^λ(x) = 2λx(−1−λ+cx²/3), c=4+λ(6+2λ)  (λ=0: x(−2+4x²/3)) */

/* Laguerre polynomials (gsl_sf_laguerre) — section 3c */

DEVICE_FUNC slc_result slc_sf_laguerre_1_r (bool compute_err, slc_type a, slc_type x); /* L₁^a(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_laguerre_1   (slc_type a, slc_type x);                   /* L₁^a(x) = 1+a−x */
DEVICE_FUNC slc_result slc_sf_laguerre_2_r (bool compute_err, slc_type a, slc_type x); /* L₂^a(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_laguerre_2   (slc_type a, slc_type x);                   /* L₂^a(x) = ½(2+a)(1+a) − (2+a)x + ½x²/(2+a); special case a=−2 */
DEVICE_FUNC slc_result slc_sf_laguerre_3_r (bool compute_err, slc_type a, slc_type x); /* L₃^a(x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_laguerre_3   (slc_type a, slc_type x);                   /* L₃^a(x) Horner form; special cases a=−2, a=−3 */
DEVICE_FUNC slc_result slc_sf_laguerre_n_r (bool compute_err, int n, slc_type a, slc_type x); /* Lₙ^a(x) via three-term recurrence */
DEVICE_FUNC slc_type   slc_sf_laguerre_n   (int n, slc_type a, slc_type x);

/* Elliptic integrals (gsl_sf_ellint) — mode param dropped; precision is compile-time */

/* Carlson symmetric forms (internal + public) */
DEVICE_FUNC slc_result slc_sf_ellint_RF_r    (bool compute_err, slc_type x, slc_type y, slc_type z);                      /* RF(x,y,z) = ½∫dt/√((t+x)(t+y)(t+z)) */
DEVICE_FUNC slc_type   slc_sf_ellint_RF      (slc_type x, slc_type y, slc_type z);
DEVICE_FUNC slc_result slc_sf_ellint_RD_r    (bool compute_err, slc_type x, slc_type y, slc_type z);                      /* RD(x,y,z) = 3/2∫dt/((t+x)½(t+y)½(t+z)^(3/2)) */
DEVICE_FUNC slc_type   slc_sf_ellint_RD      (slc_type x, slc_type y, slc_type z);
DEVICE_FUNC slc_result slc_sf_ellint_RC_r    (bool compute_err, slc_type x, slc_type y);                                  /* RC(x,y) = RF(x,y,y) degenerate case */
DEVICE_FUNC slc_type   slc_sf_ellint_RC      (slc_type x, slc_type y);
DEVICE_FUNC slc_result slc_sf_ellint_RJ_r    (bool compute_err, slc_type x, slc_type y, slc_type z, slc_type p);          /* RJ(x,y,z,p) fourth Carlson form */
DEVICE_FUNC slc_type   slc_sf_ellint_RJ      (slc_type x, slc_type y, slc_type z, slc_type p);

/* Complete elliptic integrals */
DEVICE_FUNC slc_result slc_sf_ellint_Kcomp_r (bool compute_err, slc_type k);                                              /* K(k) complete elliptic 1st kind */
DEVICE_FUNC slc_type   slc_sf_ellint_Kcomp   (slc_type k);                                                                /* K(k) = RF(0, 1−k², 1); A&S 17.3.34 near k=1 */
DEVICE_FUNC slc_result slc_sf_ellint_Ecomp_r (bool compute_err, slc_type k);                                              /* E(k) complete elliptic 2nd kind */
DEVICE_FUNC slc_type   slc_sf_ellint_Ecomp   (slc_type k);                                                                /* E(k) = RF(0,1−k²,1) − k²/3·RD(0,1−k²,1); A&S 17.3.36 near k=1 */
DEVICE_FUNC slc_result slc_sf_ellint_Dcomp_r (bool compute_err, slc_type k);                                              /* D(π/2,k) = RD(0,1−k²,1)/3; internal helper for ellint_D periodicity */
DEVICE_FUNC slc_type   slc_sf_ellint_Dcomp   (slc_type k);
DEVICE_FUNC slc_result slc_sf_ellint_Pcomp_r (bool compute_err, slc_type k, slc_type n);                                  /* Π(n,k) = RF(0,1−k²,1) − n/3·RJ(0,1−k²,1,1+n) */
DEVICE_FUNC slc_type   slc_sf_ellint_Pcomp   (slc_type k, slc_type n);

/* Incomplete elliptic integrals */
DEVICE_FUNC slc_result slc_sf_ellint_F_r     (bool compute_err, slc_type phi, slc_type k);                                /* F(φ,k) = sinφ·RF(cos²φ, 1−k²sin²φ, 1) + 2nc·K(k) */
DEVICE_FUNC slc_type   slc_sf_ellint_F       (slc_type phi, slc_type k);
DEVICE_FUNC slc_result slc_sf_ellint_E_r     (bool compute_err, slc_type phi, slc_type k);                                /* E(φ,k) = sinφ·RF − k²sin³φ/3·RD + 2nc·E(k) */
DEVICE_FUNC slc_type   slc_sf_ellint_E       (slc_type phi, slc_type k);
DEVICE_FUNC slc_result slc_sf_ellint_D_r     (bool compute_err, slc_type phi, slc_type k);                                /* D(φ,k) = sin³φ/3·RD(cos²φ,1−k²sin²φ,1) + 2nc·D(π/2,k) */
DEVICE_FUNC slc_type   slc_sf_ellint_D       (slc_type phi, slc_type k);
DEVICE_FUNC slc_result slc_sf_ellint_P_r     (bool compute_err, slc_type phi, slc_type k, slc_type n);                    /* P(φ,k,n) = sinφ·RF − n·sin³φ/3·RJ + 2nc·Π(n,k) */
DEVICE_FUNC slc_type   slc_sf_ellint_P       (slc_type phi, slc_type k, slc_type n);

/* Jacobi elliptic functions (gsl_sf_elljac) */

DEVICE_FUNC slc_vec3_result slc_sf_elljac_r (bool compute_err, slc_type u, slc_type m); /* sn/cn/dn(u,m) → .val=(sn,cn,dn); no GSL error estimate */
DEVICE_FUNC slc_vec3_type   slc_sf_elljac   (slc_type u, slc_type m);                   /* .x=sn, .y=cn, .z=dn */

/* Hypergeometric functions (gsl_sf_hyperg) */

DEVICE_FUNC slc_result slc_sf_hyperg_1F1_int_r (bool compute_err, slc_int_type m, slc_int_type n, slc_type x); /* M(m;n;x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_hyperg_1F1_int   (slc_int_type m, slc_int_type n, slc_type x);                   /* M(m;n;x) = Σ(m)_k xᵏ/((n)_k k!) */
DEVICE_FUNC slc_result slc_sf_hyperg_U_int_r   (bool compute_err, slc_int_type m, slc_int_type n, slc_type x); /* U(m;n;x) with error estimate */
DEVICE_FUNC slc_type   slc_sf_hyperg_U_int     (slc_int_type m, slc_int_type n, slc_type x);                   /* U(m;n;x) = 1/Γ(m) ∫₀^∞ e^(−xt) t^(m−1)(1+t)^(n−m−1) dt */

DEVICE_FUNC slc_result slc_sf_hyperg_0F1_r         (bool compute_err, slc_type c, slc_type x);                           /* ₀F₁(;c;x) = Σ xᵏ/((c)_k k!) */
DEVICE_FUNC slc_type   slc_sf_hyperg_0F1           (slc_type c, slc_type x);
DEVICE_FUNC slc_result slc_sf_hyperg_1F1_r         (bool compute_err, slc_type a, slc_type b, slc_type x);               /* ₁F₁(a;b;x) = M(a;b;x) Kummer M */
DEVICE_FUNC slc_type   slc_sf_hyperg_1F1           (slc_type a, slc_type b, slc_type x);
DEVICE_FUNC slc_result slc_sf_hyperg_U_r           (bool compute_err, slc_type a, slc_type b, slc_type x);               /* U(a;b;x) Tricomi confluent hypergeometric */
DEVICE_FUNC slc_type   slc_sf_hyperg_U             (slc_type a, slc_type b, slc_type x);
DEVICE_FUNC slc_result slc_sf_hyperg_2F0_r         (bool compute_err, slc_type a, slc_type b, slc_type x);               /* ₂F₀(a,b;x) = (−1/x)^a·U(a,1+a−b,−1/x); x<0 only */
DEVICE_FUNC slc_type   slc_sf_hyperg_2F0           (slc_type a, slc_type b, slc_type x);
DEVICE_FUNC slc_result slc_sf_hyperg_2F1_r         (bool compute_err, slc_type a, slc_type b, slc_type c, slc_type x);  /* ₂F₁(a,b;c;x) Gauss hypergeometric, |x|<1 */
DEVICE_FUNC slc_type   slc_sf_hyperg_2F1           (slc_type a, slc_type b, slc_type c, slc_type x);
DEVICE_FUNC slc_result slc_sf_hyperg_2F1_conj_r    (bool compute_err, slc_type aR, slc_type aI, slc_type c, slc_type x); /* ₂F₁(aR+iaI,aR−iaI;c;x) conjugate-pair params */
DEVICE_FUNC slc_type   slc_sf_hyperg_2F1_conj      (slc_type aR, slc_type aI, slc_type c, slc_type x);
DEVICE_FUNC slc_result slc_sf_hyperg_2F1_renorm_r       (bool compute_err, slc_type a, slc_type b, slc_type c, slc_type x);  /* ₂F₁(a,b;c;x)/Γ(c) regularized */
DEVICE_FUNC slc_type   slc_sf_hyperg_2F1_renorm         (slc_type a, slc_type b, slc_type c, slc_type x);
DEVICE_FUNC slc_result slc_sf_hyperg_2F1_conj_renorm_r  (bool compute_err, slc_type aR, slc_type aI, slc_type c, slc_type x); /* ₂F₁_conj/Γ(c) */
DEVICE_FUNC slc_type   slc_sf_hyperg_2F1_conj_renorm    (slc_type aR, slc_type aI, slc_type c, slc_type x);

/* Mathieu characteristic values (gsl_sf_mathieu) — section 3c */

DEVICE_FUNC slc_result slc_sf_mathieu_a_r (bool compute_err, int order, slc_type q); /* aₙ(q) with error estimate */
DEVICE_FUNC slc_type   slc_sf_mathieu_a   (int order, slc_type q);                   /* aₙ(q) even Mathieu characteristic value */
DEVICE_FUNC slc_result slc_sf_mathieu_b_r (bool compute_err, int order, slc_type q); /* bₙ(q) with error estimate */
DEVICE_FUNC slc_type   slc_sf_mathieu_b   (int order, slc_type q);                   /* bₙ(q) odd Mathieu characteristic value, n≥1 */

/* Coulomb wave functions (gsl_sf_coulomb) — section 3c */

DEVICE_FUNC slc_result slc_sf_hydrogenicR_1_r (bool compute_err, slc_type Z, slc_type r); /* hydrogen 1s radial with error estimate */
DEVICE_FUNC slc_type   slc_sf_hydrogenicR_1   (slc_type Z, slc_type r);                   /* 2Z^(3/2)·e^(−Zr) */
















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
#include "expint.inc"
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