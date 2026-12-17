#ifndef _SLC_SPECFUNC_LEGENDRE_INC_
#define _SLC_SPECFUNC_LEGENDRE_INC_

DEVICE_FUNC slc_result slc_sf_legendre_P1_r (bool compute_err, slc_type x) { return SLC_RESULT(x, SLC_TYPE(0.0)); }
DEVICE_FUNC slc_type   slc_sf_legendre_P1   (slc_type x)                   { return x; }

DEVICE_FUNC slc_result slc_sf_legendre_P2_r(bool compute_err, slc_type x)
{
    slc_type val = SLC_TYPE(0.5) * (SLC_TYPE(3.0)*x*x - SLC_TYPE(1.0));
    slc_type err = compute_err
                   ? SLC_TYPE(SLC_EPSILON) * (FABS(SLC_TYPE(3.0)*x*x) + SLC_TYPE(1.0))
                   : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_legendre_P2(slc_type x) { return slc_sf_legendre_P2_r(false, x).x; }

DEVICE_FUNC slc_result slc_sf_legendre_P3_r(bool compute_err, slc_type x)
{
    slc_type val = SLC_TYPE(0.5) * x * (SLC_TYPE(5.0)*x*x - SLC_TYPE(3.0));
    slc_type err = compute_err
                   ? SLC_TYPE(SLC_EPSILON) * (FABS(val) + SLC_TYPE(0.5)*FABS(x)*(FABS(SLC_TYPE(5.0)*x*x) + SLC_TYPE(3.0)))
                   : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_legendre_P3(slc_type x) { return slc_sf_legendre_P3_r(false, x).x; }

/* -------------------------------------------------------------------------
 * Q₀(x) = ½ log((1+x)/(1−x))  for |x| < 1,  ½ log((x+1)/(x−1)) for x > 1
 * Domain: x > −1, x ≠ 1
 *
 * Four branches (GSL gsl_sf_legendre_Q0_e):
 *   domain     (x ≤ −1 or x == 1)              → NaN
 *   small |x|  (x² < ROOT6_DBL_EPSILON, ~0.05) → Taylor: x·Σ x^{2k}/(2k+1)
 *   |x| < 1                                     → ½ log((1+x)/(1−x))
 *   1 < x < 10                                  → ½ log((x+1)/(x−1))
 *   x ≥ 10                                      → (1/x) Horner in y=1/x²
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_legendre_Q0_r(bool compute_err, slc_type x)
{
    if (x <= SLC_TYPE(-1.0) || x == SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type val, err;

    if (x*x < SLC_TYPE(SLC_ROOT6_DBL_EPSILON)) {
        slc_type y = x * x;
        val = x * (SLC_TYPE(1.0) + y*(SLC_TYPE(1.0/3.0) + y*(SLC_TYPE(1.0/5.0) + y*(SLC_TYPE(1.0/7.0) + y*(SLC_TYPE(1.0/9.0) + y*SLC_TYPE(1.0/11.0))))));
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(x) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(1.0)) {
        val = SLC_TYPE(0.5) * log((SLC_TYPE(1.0) + x) / (SLC_TYPE(1.0) - x));
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(10.0)) {
        val = SLC_TYPE(0.5) * log((x + SLC_TYPE(1.0)) / (x - SLC_TYPE(1.0)));
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        slc_type y = SLC_TYPE(1.0) / (x * x);
        val = (SLC_TYPE(1.0) / x) * (SLC_TYPE(1.0) + y*(SLC_TYPE(1.0/3.0) + y*(SLC_TYPE(1.0/5.0) + y*(SLC_TYPE(1.0/7.0) + y*(SLC_TYPE(1.0/9.0) + y*(SLC_TYPE(1.0/11.0) + y*(SLC_TYPE(1.0/13.0) + y*SLC_TYPE(1.0/15.0))))))));
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_legendre_Q0(slc_type x) { return slc_sf_legendre_Q0_r(false, x).x; }

/* -------------------------------------------------------------------------
 * Q₁(x) = x·Q₀(x) − 1
 * Domain: x > −1, x ≠ 1
 *
 * Four branches (GSL gsl_sf_legendre_Q1_e):
 *   domain     (x ≤ −1 or x == 1)              → NaN
 *   small |x|  (x² < ROOT6_DBL_EPSILON, ~0.05) → Taylor: x²·Σ x^{2k}/(2k+1) − 1
 *   |x| < 1                                     → ½x log((1+x)/(1−x)) − 1
 *   1 < x < 6                                   → ½x log((x+1)/(x−1)) − 1
 *   x ≥ 6                                       → (1/(3x²)) Horner in y=1/x²
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_legendre_Q1_r(bool compute_err, slc_type x)
{
    if (x <= SLC_TYPE(-1.0) || x == SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type val, err;

    if (x*x < SLC_TYPE(SLC_ROOT6_DBL_EPSILON)) {
        slc_type y = x * x;
        val = y * (SLC_TYPE(1.0) + y*(SLC_TYPE(1.0/3.0) + y*(SLC_TYPE(1.0/5.0) + y*(SLC_TYPE(1.0/7.0) + y*(SLC_TYPE(1.0/9.0) + y*SLC_TYPE(1.0/11.0)))))) - SLC_TYPE(1.0);
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(1.0)) {
        val = SLC_TYPE(0.5) * x * log((SLC_TYPE(1.0) + x) / (SLC_TYPE(1.0) - x)) - SLC_TYPE(1.0);
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (x < SLC_TYPE(6.0)) {
        val = SLC_TYPE(0.5) * x * log((x + SLC_TYPE(1.0)) / (x - SLC_TYPE(1.0))) - SLC_TYPE(1.0);
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        slc_type y = SLC_TYPE(1.0) / (x * x);
        val = (SLC_TYPE(1.0) / (SLC_TYPE(3.0)*x*x)) * (SLC_TYPE(1.0) + y*(SLC_TYPE(3.0/5.0) + y*(SLC_TYPE(3.0/7.0) + y*(SLC_TYPE(3.0/9.0) + y*(SLC_TYPE(3.0/11.0) + y*(SLC_TYPE(3.0/13.0) + y*(SLC_TYPE(3.0/15.0) + y*(SLC_TYPE(3.0/17.0) + y*SLC_TYPE(3.0/19.0)))))))));
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_legendre_Q1(slc_type x) { return slc_sf_legendre_Q1_r(false, x).x; }

/* -------------------------------------------------------------------------
 * slc_sf_legendre_Pl_r -- Pₗ(x) order-l Legendre polynomial, |x| ≤ 1
 *
 * GSL reference: gsl/specfunc/legendre_poly.c : gsl_sf_legendre_Pl_e
 *
 * Branches:
 *   l < 0 || |x| > 1          : NaN (domain error)
 *   l == 0                    : 1
 *   l == 1                    : x
 *   l == 2                    : (3x²−1)/2;  err = ε(3x²+1)
 *   x == 1                    : 1
 *   x == -1                   : (−1)^l
 *   l < 100000                : Bonnet upward recurrence
 *                               P_l = ((2l−1)x P_{l−1} − (l−1)P_{l−2}) / l
 *                               err_l = (|x|(2l−1) err_{l−1} + (l−1) err_{l−2}) / (2l)
 *                               final err += l·|P_l|·ε
 *   l ≥ 100000                : Olver asymptotic
 *                               u=l+½, th=acos(x), pre=√(th/sin th)
 *                               result = pre·(J₀(u·th) + (th/u)·B₀₀·J₋₁(u·th))
 *
 * Dependencies: SLC_IS_ODD, SLC_EPSILON, FABS, acos, sqrt,
 *               slc_sf_bessel_J0, slc_sf_bessel_Jn (l≥100000 only),
 *               SLC_TYPE, SLC_RESULT, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_legendre_Pl_r(bool compute_err, int l, slc_type x)
{
    if (l < 0 || x < SLC_TYPE(-1.0) || x > SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    if (l == 0) {
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    } else if (l == 1) {
        return SLC_RESULT(x, SLC_TYPE(0.0));
    } else if (l == 2) {
        slc_type val = SLC_TYPE(0.5) * (SLC_TYPE(3.0)*x*x - SLC_TYPE(1.0));
        slc_type err = compute_err
                     ? SLC_TYPE(SLC_EPSILON) * (FABS(SLC_TYPE(3.0)*x*x) + SLC_TYPE(1.0))
                     : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else if (x == SLC_TYPE(1.0)) {
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    } else if (x == SLC_TYPE(-1.0)) {
        slc_type val = SLC_IS_ODD(l) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);
        return SLC_RESULT(val, SLC_TYPE(0.0));
    } else if (l < 100000) {
        /* Bonnet upward recurrence: l·P_l = (2l−1)·x·P_{l-1} − (l−1)·P_{l-2} */
        slc_type p_lm2 = SLC_TYPE(1.0);                          /* P_0 */
        slc_type p_lm1 = x;                                      /* P_1 */
        slc_type p_l   = p_lm1;
        slc_type e_lm2 = SLC_TYPE(SLC_EPSILON);
        slc_type e_lm1 = FABS(x) * SLC_TYPE(SLC_EPSILON);
        slc_type e_l   = e_lm1;
        for (int ell = 2; ell <= l; ell++) {
            p_l = (x * SLC_TYPE(2*ell - 1) * p_lm1 - SLC_TYPE(ell - 1) * p_lm2) / SLC_TYPE(ell);
            e_l = SLC_TYPE(0.5) * (FABS(x) * SLC_TYPE(2*ell - 1) * e_lm1
                                 + SLC_TYPE(ell - 1) * e_lm2) / SLC_TYPE(ell);
            p_lm2 = p_lm1;  p_lm1 = p_l;
            e_lm2 = e_lm1;  e_lm1 = e_l;
        }
        slc_type err = compute_err
                     ? e_l + SLC_TYPE(l) * FABS(p_l) * SLC_TYPE(SLC_EPSILON)
                     : SLC_TYPE(0.0);
        return SLC_RESULT(p_l, err);
    } else {
        /* Olver asymptotic [Olver, p.473]: u = l+½, th = acos(x) */
        slc_type u  = SLC_TYPE(l) + SLC_TYPE(0.5);
        slc_type th = acos(x);
        slc_type pre, B00;
        if (th < SLC_TYPE(SLC_ROOT4_EPSILON)) {
            B00 = (SLC_TYPE(1.0) + th*th / SLC_TYPE(15.0)) / SLC_TYPE(24.0);
            pre = SLC_TYPE(1.0) + th*th / SLC_TYPE(12.0);
        } else {
            slc_type sin_th = sqrt(SLC_TYPE(1.0) - x*x);
            slc_type cot_th = x / sin_th;
            B00 = SLC_TYPE(1.0/8.0) * (SLC_TYPE(1.0) - th * cot_th) / (th * th);
            pre = sqrt(th / sin_th);
        }
        slc_type c1    = th / u * B00;
        slc_result J0  = slc_sf_bessel_Jn_r(compute_err, 0,  u * th);
        slc_result Jm1 = slc_sf_bessel_Jn_r(compute_err, -1, u * th);
        slc_type val   = pre * (J0.x + c1 * Jm1.x);
        slc_type err   = compute_err
                       ? pre * (J0.y + FABS(c1) * Jm1.y)
                             + SLC_TYPE(SLC_SQRT_EPSILON) * FABS(val)
                       : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_type slc_sf_legendre_Pl(int l, slc_type x)
{
    return slc_sf_legendre_Pl_r(false, l, x).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_legendre_Ql_r -- Qₗ(x) order-l Legendre function of the 2nd kind
 *
 * GSL reference: gsl/specfunc/legendre_Qn.c : gsl_sf_legendre_Ql_e
 *
 * Branches:
 *   x ≤ −1 || x == 1 || l < 0 : NaN (domain error)
 *   l == 0                     : slc_sf_legendre_Q0_r
 *   l == 1                     : slc_sf_legendre_Q1_r
 *   l > 100000                 : legendre_Ql_asymp_unif (inlined):
 *       x < 1: u=l+½, th=acos(x), pre=√(th/sin th)
 *              result = pre·(−π/2)·(Y₀(u·th) + (th/u)·B₀₀·Y₁(u·th))
 *              depends: slc_sf_bessel_Y0, slc_sf_bessel_Y1, slc_sf_multiply_r
 *       x > 1: u=l+½, xi=acosh(x), pre=√(xi/sinh xi)
 *              result = pre·exp(−u·xi)·(K₀ˢ(u·xi) − (xi/u)·B₀₀·K₁ˢ(u·xi))
 *              depends: slc_sf_bessel_K0_scaled, slc_sf_bessel_K1_scaled,
 *                       slc_sf_exp_mult_r
 *   x < 1 (forward recurrence from Q0, Q1):
 *       Qₗ₊₁ = ((2l+1)x Qₗ − l Qₗ₋₁) / (l+1)
 *       err = l·ε·|Qₗ|
 *       depends: slc_sf_legendre_Q0_r, slc_sf_legendre_Q1_r
 *   x > 1 (backward recurrence seeded by CF1):
 *       rat = legendreQ_CF1_xgt1(l, x) [inlined Lentz CF, 5000 iter max]
 *       seed: Qellp1 = rat·√MIN, Qell = √MIN
 *       Qₗ₋₁ = ((2l+1)x Qₗ − (l+1)Qₗ₊₁) / l
 *       normalise against Q0 or Q1 depending on which seed is larger
 *       err = l·ε·|result|
 *       depends: slc_sf_legendre_Q0_r, slc_sf_legendre_Q1_r
 *
 * Dependencies: slc_sf_legendre_Q0_r, slc_sf_legendre_Q1_r,
 *               slc_sf_bessel_Y0, slc_sf_bessel_Y1 (l>100000, x<1),
 *               slc_sf_bessel_K0_scaled, slc_sf_bessel_K1_scaled,
 *               slc_sf_exp_mult_r (l>100000, x>1),
 *               slc_sf_multiply_r (l>100000, x<1),
 *               SLC_SQRT_MIN, SLC_EPSILON, FABS, acos, acosh, sqrt,
 *               SLC_TYPE, SLC_RESULT, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_legendre_Ql_r(bool compute_err, int l, slc_type x)
{
    if (l < 0 || x <= SLC_TYPE(-1.0) || x == SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    if (l == 0) return slc_sf_legendre_Q0_r(compute_err, x);
    if (l == 1) return slc_sf_legendre_Q1_r(compute_err, x);

    if (l > 100000) {
        /* Olver uniform asymptotic; GSL reference: legendre_Ql_asymp_unif */
        slc_type u = SLC_TYPE(l) + SLC_TYPE(0.5);
        if (x < SLC_TYPE(1.0)) {
            slc_type th     = acos(x);
            slc_type sinth  = sqrt(SLC_TYPE(1.0) - x*x);
            slc_type B00    = (SLC_TYPE(1.0)/sinth - sinth/(th*th))
                              / (SLC_TYPE(8.0)*u);
            slc_type pre    = sqrt(th / sinth);
            slc_type Y0v    = slc_sf_bessel_Y0(u * th);
            slc_type Y1v    = slc_sf_bessel_Y1(u * th);
            slc_type sum    = -SLC_TYPE(M_PI_2) * (Y0v + (th/u) * B00 * Y1v);
            slc_result r    = slc_sf_multiply_r(compute_err, pre, sum);
            slc_type err    = compute_err
                            ? FABS(r.y) + SLC_TYPE(SLC_SQRT_EPSILON)*FABS(r.x)
                            : SLC_TYPE(0.0);
            return SLC_RESULT(r.x, err);
        } else {
            slc_type xi     = acosh(x);
            slc_type sinhxi = sinh(xi);
            slc_type B00    = (SLC_TYPE(1.0)/sinhxi - sinhxi/(xi*xi))
                              / (SLC_TYPE(8.0)*u);
            slc_type pre    = sqrt(xi / sinhxi);
            slc_type K0s    = slc_sf_bessel_K0_scaled(u * xi);
            slc_type K1s    = slc_sf_bessel_K1_scaled(u * xi);
            slc_type sum    = K0s - (xi/u) * B00 * K1s;
            slc_result r    = slc_sf_exp_mult_r(compute_err, -u*xi, pre*sum);
            slc_type err    = compute_err
                            ? SLC_TYPE(SLC_EPSILON)*FABS(r.x)*u*xi
                              + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*FABS(r.x)
                            : SLC_TYPE(0.0);
            return SLC_RESULT(r.x, err);
        }
    }

    if (x < SLC_TYPE(1.0)) {
        /* Forward Bonnet recurrence; stable for x ∈ (−1, 1) */
        slc_result Q0r  = slc_sf_legendre_Q0_r(compute_err, x);
        slc_result Q1r  = slc_sf_legendre_Q1_r(compute_err, x);
        slc_type Qellm1 = Q0r.x;
        slc_type Qell   = Q1r.x;
        for (int ell = 1; ell < l; ell++) {
            slc_type Qnxt = (x * SLC_TYPE(2*ell+1) * Qell
                             - SLC_TYPE(ell) * Qellm1) / SLC_TYPE(ell+1);
            Qellm1 = Qell;
            Qell   = Qnxt;
        }
        slc_type err = compute_err
                     ? SLC_TYPE(l) * SLC_TYPE(SLC_EPSILON) * FABS(Qell)
                     : SLC_TYPE(0.0);
        return SLC_RESULT(Qell, err);
    }

    /* x > 1: backward recurrence seeded by Lentz CF for Q_{l+1}/Q_l */
    {
        const int maxiter = 5000;
        slc_type Anm2 = SLC_TYPE(1.0);
        slc_type Bnm2 = SLC_TYPE(0.0);
        slc_type Anm1 = SLC_TYPE(0.0);
        slc_type Bnm1 = SLC_TYPE(1.0);
        slc_type a1   = SLC_TYPE(l + 1);
        slc_type b1   = SLC_TYPE(2*l + 3) * x;
        slc_type An   = b1*Anm1 + a1*Anm2;
        slc_type Bn   = b1*Bnm1 + a1*Bnm2;
        slc_type fn   = An / Bn;
        for (int n = 2; n <= maxiter; n++) {
            Anm2 = Anm1; Bnm2 = Bnm1;
            Anm1 = An;   Bnm1 = Bn;
            slc_type lna = SLC_TYPE(l + n);
            slc_type an  = -(lna * lna);
            slc_type bn  = (SLC_TYPE(2.0)*lna + SLC_TYPE(1.0)) * x;
            An = bn*Anm1 + an*Anm2;
            Bn = bn*Bnm1 + an*Bnm2;
            if (FABS(An) > SLC_TYPE(SLC_SQRT_MAX) || FABS(Bn) > SLC_TYPE(SLC_SQRT_MAX)) {
                An /= SLC_TYPE(SLC_SQRT_MAX); Bn /= SLC_TYPE(SLC_SQRT_MAX);
                Anm1 /= SLC_TYPE(SLC_SQRT_MAX); Bnm1 /= SLC_TYPE(SLC_SQRT_MAX);
            }
            slc_type old_fn = fn;
            fn = An / Bn;
            if (FABS(old_fn/fn - SLC_TYPE(1.0)) < SLC_TYPE(4.0)*SLC_TYPE(SLC_EPSILON))
                break;
        }

        /* Seed backward recurrence with proportional Q_{l+1}/Q_l ratio */
        slc_type Qellp1 = fn * SLC_TYPE(SLC_SQRT_MIN);
        slc_type Qell   = SLC_TYPE(SLC_SQRT_MIN);
        for (int ell = l; ell >= 1; ell--) {
            slc_type Qprv = (x * SLC_TYPE(2*ell+1) * Qell
                             - SLC_TYPE(ell+1) * Qellp1) / SLC_TYPE(ell);
            Qellp1 = Qell;
            Qell   = Qprv;
        }
        /* After loop: Qell ∝ Q_0, Qellp1 ∝ Q_1 (unnormalized) */

        slc_result Q0r = slc_sf_legendre_Q0_r(compute_err, x);
        slc_result Q1r = slc_sf_legendre_Q1_r(compute_err, x);
        slc_type val;
        if (FABS(Qell) > FABS(Qellp1)) {
            val = Q0r.x / Qell * SLC_TYPE(SLC_SQRT_MIN);
        } else {
            val = Q1r.x / Qellp1 * SLC_TYPE(SLC_SQRT_MIN);
        }
        slc_type err = compute_err
                     ? SLC_TYPE(l) * SLC_TYPE(SLC_EPSILON) * FABS(val)
                     : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_type slc_sf_legendre_Ql(int l, slc_type x)
{
    return slc_sf_legendre_Ql_r(false, l, x).x;
}

#endif
