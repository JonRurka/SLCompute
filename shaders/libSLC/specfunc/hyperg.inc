#ifndef _SLC_HYPERG_INC_
#define _SLC_HYPERG_INC_

/* =========================================================================
 * Private helpers for 1F1 integer-parameter computation
 * ========================================================================= */

/* Power series M(a; b; x) = Σ (a)_k xᵏ / ((b)_k k!)
 * GSL reference: gsl/specfunc/hyperg.c : hyperg_1F1_series */
DEVICE_FUNC slc_result slc_hyperg_1f1_series(slc_type a, slc_type b, slc_type x)
{
    const slc_type SUM_LARGE = SLC_TYPE(SLC_MAX) / SLC_TYPE(1024.0);
    slc_type sum   = SLC_TYPE(1.0);
    slc_type absum = SLC_TYPE(1.0);
    slc_type term  = SLC_TYPE(1.0);
    for (int k = 0; k < 10000; k++) {
        slc_type kf = SLC_TYPE(k);
        term  *= (a + kf) * x / ((b + kf) * (kf + SLC_TYPE(1.0)));
        sum   += term;
        absum += FABS(term);
        if (absum >= SUM_LARGE) break;
        if (FABS(term) < SLC_TYPE(0.25) * SLC_TYPE(SLC_EPSILON) * FABS(sum)) break;
    }
    return SLC_RESULT(sum, SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * absum);
}

/* Polynomial M(-N; b; x): (−N)_{N+1}=0 so the series terminates at k=N.
 * GSL reference: gsl/specfunc/hyperg_1F1.c : hyperg_1F1_negpoly */
DEVICE_FUNC slc_result slc_hyperg_1f1_negpoly(int neg_a, slc_type b, slc_type x)
{
    slc_type sum   = SLC_TYPE(1.0);
    slc_type absum = SLC_TYPE(1.0);
    slc_type term  = SLC_TYPE(1.0);
    for (int k = 0; k < neg_a; k++) {
        slc_type kf = SLC_TYPE(k);
        term  *= (SLC_TYPE(-neg_a) + kf) * x / ((b + kf) * (kf + SLC_TYPE(1.0)));
        sum   += term;
        absum += FABS(term);
    }
    slc_type n_sqrt = sqrt(SLC_TYPE(neg_a));
    return SLC_RESULT(sum,
        SLC_TYPE(2.0) * (n_sqrt + SLC_TYPE(1.0)) * SLC_TYPE(SLC_EPSILON) * FABS(sum));
}

/* M(a; b; x) for positive integers a, b (a != b, b != 0).
 * GSL reference: gsl/specfunc/hyperg_1F1.c : hyperg_1F1_posint
 * SLC port diverges from GSL: backward/forward Miller recursion and Gautschi
 * CF branches replaced by power series (GPU-safe, no recursion). */
DEVICE_FUNC slc_result slc_hyperg_1f1_posint(int a, int b, slc_type x)
{
    if (a == 1) {
        /* M(1; b; x) = exprel_n(b-1, x) = (b-1)!/xᵇ⁻¹ · (eˣ − Σ_{k=0}^{b-2} xᵏ/k!) */
        return slc_sf_exprel_n_r(true, b - 1, x);
    }
    if (b == a + 1) {
        /* Kummer: M(a; a+1; x) = eˣ · exprel_n(a, −x) */
        slc_type ex  = slc_sf_exp(x);
        slc_type en  = slc_sf_exprel_n(a, -x);
        slc_type val = ex * en;
        return SLC_RESULT(val, SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val));
    }
    if (a == b + 1) {
        /* M(b+1; b; x) = eˣ(1 + x/b) via Kummer M(−1;b;−x) */
        slc_type ex  = slc_sf_exp(x);
        slc_type val = ex * (SLC_TYPE(1.0) + x / SLC_TYPE(b));
        return SLC_RESULT(val, SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val));
    }
    if (a == b + 2) {
        /* M(b+2; b; x) = eˣ(1 + x/b·(2 + x/(b+1))) via Kummer M(−2;b;−x) */
        slc_type ex  = slc_sf_exp(x);
        slc_type val = ex * (SLC_TYPE(1.0) + x / SLC_TYPE(b) * (SLC_TYPE(2.0) + x / SLC_TYPE(b + 1)));
        return SLC_RESULT(val, SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val));
    }
    return slc_hyperg_1f1_series(SLC_TYPE(a), SLC_TYPE(b), x);
}

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_1F1_int_r -- Kummer confluent hypergeometric M(m; n; x)
 *                            with integer parameters m, n
 *
 * GSL reference: gsl/specfunc/hyperg_1F1.c : gsl_sf_hyperg_1F1_int_e
 *
 * M(m; n; x) = Σ_{k=0}^{∞} (m)_k xᵏ / ((n)_k k!)
 *
 * Sub-cases:
 *   x=0 → 1;  m=0 → 1;  m=n → eˣ;  n=0 → singularity
 *   n<0 & n≤m≤0 → polynomial via slc_hyperg_1f1_negpoly;  n<0 else → singularity
 *   m<0 & n>0   → Kummer: eˣ · M(n-m; n; -x)
 *   else        → slc_hyperg_1f1_posint (special sub-cases then series fallback)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_1F1_int_r(bool compute_err, slc_int_type m, slc_int_type n, slc_type x)
{
    if (n == 0)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    if (x == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    if (m == 0)
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    if (m == n) {
        slc_type ex = slc_sf_exp(x);
        slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(ex) : SLC_TYPE(0.0);
        return SLC_RESULT(ex, err);
    }

    if (n < 0) {
        /* M(m;n;x) with n<0 is a polynomial iff n ≤ m ≤ 0 (series terminates
         * at k=-m before the pole of (n)_k at k=-n, since m≥n → -m≤-n) */
        if (m >= n && m <= 0)
            return slc_hyperg_1f1_negpoly(-m, SLC_TYPE(n), x);
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    }

    /* n > 0 from here */
    if (m < 0) {
        /* Kummer: M(m;n;x) = eˣ · M(n-m; n; -x),  n-m > n > 0 */
        slc_result km  = slc_hyperg_1f1_posint(n - m, n, -x);
        slc_type   ex  = slc_sf_exp(x);
        slc_type   val = ex * km.x;
        slc_type   err = compute_err
                       ? FABS(ex) * km.y + SLC_TYPE(SLC_EPSILON) * FABS(val)
                       : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* m > 0, n > 0, m != n */
    return slc_hyperg_1f1_posint(m, n, x);
}

DEVICE_FUNC slc_type slc_sf_hyperg_1F1_int(slc_int_type m, slc_int_type n, slc_type x)
{
    return slc_sf_hyperg_1F1_int_r(false, m, n, x).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_U_int_r -- Tricomi confluent hypergeometric U(m; n; x)
 *                          with integer parameters m, n
 *
 * GSL reference: gsl/specfunc/hyperg_U.c : gsl_sf_hyperg_U_int_e
 *
 * U(m; n; x) = 1/Γ(m) ∫₀^∞ e^(−xt) t^(m−1) (1+t)^(n−m−1) dt,  x > 0
 *
 * Dependencies: (not yet ported)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_U_int_r(bool compute_err, slc_int_type m, slc_int_type n, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}

DEVICE_FUNC slc_type slc_sf_hyperg_U_int(slc_int_type m, slc_int_type n, slc_type x)
{
    return slc_sf_hyperg_U_int_r(false, m, n, x).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_0F1_r -- Confluent hypergeometric limit function ₀F₁(;c;x)
 *
 * GSL reference: gsl/specfunc/hyperg_0F1.c : gsl_sf_hyperg_0F1_e
 *
 * ₀F₁(;c;x) = Σ_{k=0}^∞ xᵏ / ((c)_k k!)
 *
 * For x > 0: Γ(c) · x^((1−c)/2) · I_{c−1}(2√x)
 * For x < 0: Γ(c) · (−x)^((1−c)/2) · J_{c−1}(2√(−x))
 *
 * Dependencies:
 *   - slc_sf_bessel_Inu_r (modified Bessel I, not yet ported) — large x
 *   - slc_sf_bessel_Jnu_r (Bessel J, not yet ported)         — x < 0 large
 *   - slc_sf_gamma_r                                          — prefactor Γ(c)
 *   - Direct series sufficient for moderate |x|
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_0F1_r(bool compute_err, slc_type c, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}
DEVICE_FUNC slc_type slc_sf_hyperg_0F1(slc_type c, slc_type x) { return slc_sf_hyperg_0F1_r(false, c, x).x; }

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_1F1_r -- Kummer confluent hypergeometric M(a; b; x)
 *
 * GSL reference: gsl/specfunc/hyperg_1F1.c : gsl_sf_hyperg_1F1_e
 *
 * M(a; b; x) = Σ_{k=0}^∞ (a)_k xᵏ / ((b)_k k!)
 *
 * GSL selects among ~20 sub-cases: direct series (small x), asymptotic
 * (large |x|), Laguerre recurrence (integer b−a), Kummer's transformation
 * (x > 0, large a: M(a;b;x) = e^x M(b−a;b;−x)), and rational bounds.
 *
 * Dependencies:
 *   - slc_sf_gamma_r         — Pochhammer via ln Γ
 *   - slc_sf_log_r           — Kummer reflection log terms
 *   - slc_sf_laguerre_n_r    — Laguerre recurrence path (not yet ported)
 *   - slc_sf_hyperg_1F1_int_r — integer-parameter sub-case (already stubbed)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_1F1_r(bool compute_err, slc_type a, slc_type b, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}
DEVICE_FUNC slc_type slc_sf_hyperg_1F1(slc_type a, slc_type b, slc_type x) { return slc_sf_hyperg_1F1_r(false, a, b, x).x; }

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_U_r -- Tricomi confluent hypergeometric U(a; b; x)
 *
 * GSL reference: gsl/specfunc/hyperg_U.c : gsl_sf_hyperg_U_e
 *
 * U(a; b; x) = 1/Γ(a) ∫₀^∞ e^(−xt) t^(a−1) (1+t)^(b−a−1) dt,  x > 0
 *
 * Kummer's connection: for b not an integer,
 *   U = Γ(1−b)/Γ(a−b+1) · M(a;b;x) + Γ(b−1)/Γ(a) · x^(1−b) · M(a−b+1;2−b;x)
 *
 * Dependencies:
 *   - slc_sf_hyperg_1F1_r    — both Kummer terms
 *   - slc_sf_gamma_r         — Γ(1−b), Γ(a−b+1), Γ(b−1), Γ(a)
 *   - slc_sf_hyperg_U_int_r  — integer-parameter path (already stubbed)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_U_r(bool compute_err, slc_type a, slc_type b, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}
DEVICE_FUNC slc_type slc_sf_hyperg_U(slc_type a, slc_type b, slc_type x) { return slc_sf_hyperg_U_r(false, a, b, x).x; }

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_2F0_r -- Asymptotic hypergeometric ₂F₀(a, b; x)
 *
 * GSL reference: gsl/specfunc/hyperg_2F0.c : gsl_sf_hyperg_2F0_e
 *
 * The series Σ (a)_k(b)_k xᵏ/k! diverges for all x ≠ 0.  For x < 0:
 *   ₂F₀(a, b; x) = (−1/x)^a · U(a, 1+a−b, −1/x)
 * Domain: x < 0.
 *
 * Dependencies:
 *   - slc_sf_hyperg_U_r   — only dependency
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_2F0_r(bool compute_err, slc_type a, slc_type b, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}
DEVICE_FUNC slc_type slc_sf_hyperg_2F0(slc_type a, slc_type b, slc_type x) { return slc_sf_hyperg_2F0_r(false, a, b, x).x; }

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_2F1_r -- Gauss hypergeometric ₂F₁(a, b; c; x),  |x| < 1
 *
 * GSL reference: gsl/specfunc/hyperg_2F1.c : gsl_sf_hyperg_2F1_e
 *
 * ₂F₁(a,b;c;x) = Σ_{k=0}^∞ (a)_k(b)_k / ((c)_k k!) xᵏ
 *
 * GSL algorithm:
 *   |x| < 0.5    — direct series
 *   0.5 ≤ x < 1  — transformation z → 1−z:
 *                   = Γ(c)Γ(c−a−b)/Γ(c−a)/Γ(c−b) · ₂F₁(a,b;a+b−c+1;1−x)
 *                   + (1−x)^(c−a−b)·Γ(c)Γ(a+b−c)/Γ(a)/Γ(b) · ₂F₁(c−a,c−b;c−a−b+1;1−x)
 *   x < 0        — transformation z → x/(x−1) (maps to 0 < z < 1)
 *   x ≈ 1        — Kummer logarithmic limit when c−a−b is integer
 *
 * Dependencies:
 *   - slc_sf_gamma_r    — all Γ factors in transformation identities
 *   - slc_sf_log_r      — Kummer log limit near x=1
 *   - slc_sf_pow_int_r  — integer-power factors
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_2F1_r(bool compute_err, slc_type a, slc_type b, slc_type c, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}
DEVICE_FUNC slc_type slc_sf_hyperg_2F1(slc_type a, slc_type b, slc_type c, slc_type x) { return slc_sf_hyperg_2F1_r(false, a, b, c, x).x; }

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_2F1_conj_r -- ₂F₁(aR+iaI, aR−iaI; c; x)
 *
 * GSL reference: gsl/specfunc/hyperg_2F1.c : gsl_sf_hyperg_2F1_conj_e
 *
 * Parameters are a complex conjugate pair so the result is always real.
 * GSL uses the same series/transformation structure as 2F1 but pairs
 * consecutive terms to avoid intermediate complex arithmetic.
 *
 * Dependencies:
 *   - slc_sf_gamma_r         — Γ factors for transformation identities
 *   - slc_sf_log_r           — Kummer log limit
 *   - slc_sf_hyperg_2F1_r    — conceptual dependency; GSL implements inline
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_2F1_conj_r(bool compute_err, slc_type aR, slc_type aI, slc_type c, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}
DEVICE_FUNC slc_type slc_sf_hyperg_2F1_conj(slc_type aR, slc_type aI, slc_type c, slc_type x) { return slc_sf_hyperg_2F1_conj_r(false, aR, aI, c, x).x; }

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_2F1_renorm_r -- ₂F₁(a,b;c;x) / Γ(c)
 *
 * GSL reference: gsl/specfunc/hyperg_2F1.c : gsl_sf_hyperg_2F1_renorm_e
 *
 * Regularized form; well-defined even when c is a non-positive integer
 * (where the unregularized form has a pole but the ratio is finite).
 *
 * Dependencies:
 *   - slc_sf_hyperg_2F1_r  — numerator
 *   - slc_sf_gamma_r       — denominator Γ(c)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_2F1_renorm_r(bool compute_err, slc_type a, slc_type b, slc_type c, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}
DEVICE_FUNC slc_type slc_sf_hyperg_2F1_renorm(slc_type a, slc_type b, slc_type c, slc_type x) { return slc_sf_hyperg_2F1_renorm_r(false, a, b, c, x).x; }

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_2F1_conj_renorm_r -- ₂F₁(aR+iaI, aR−iaI; c; x) / Γ(c)
 *
 * GSL reference: gsl/specfunc/hyperg_2F1.c : gsl_sf_hyperg_2F1_conj_renorm_e
 *
 * Conjugate-pair regularized form.
 *
 * Dependencies:
 *   - slc_sf_hyperg_2F1_conj_r  — numerator
 *   - slc_sf_gamma_r            — denominator Γ(c)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_2F1_conj_renorm_r(bool compute_err, slc_type aR, slc_type aI, slc_type c, slc_type x)
{
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* stub */
}
DEVICE_FUNC slc_type slc_sf_hyperg_2F1_conj_renorm(slc_type aR, slc_type aI, slc_type c, slc_type x) { return slc_sf_hyperg_2F1_conj_renorm_r(false, aR, aI, c, x).x; }

#endif /* _SLC_HYPERG_INC_ */
