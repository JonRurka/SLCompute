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

/* Steed's continued fraction giving a·U(a+1,b,x)/U(a,b,x).
 * GSL reference: gsl/specfunc/hyperg_U.c : hyperg_U_CF1 (N=0 specialization) */
DEVICE_FUNC slc_type slc_hyperg_U_CF1(slc_type a, slc_type b, slc_type x)
{
    const slc_type RECUR_BIG = sqrt(SLC_TYPE(SLC_MAX));
    slc_type Anm2 = SLC_TYPE(1.0), Bnm2 = SLC_TYPE(0.0);
    slc_type Anm1 = SLC_TYPE(0.0), Bnm1 = SLC_TYPE(1.0);
    slc_type a1   = -a;
    slc_type b1   = b - SLC_TYPE(2.0)*a - x - SLC_TYPE(2.0);
    slc_type An   = b1*Anm1 + a1*Anm2;
    slc_type Bn   = b1*Bnm1 + a1*Bnm2;
    slc_type fn   = An / Bn;
    for (int n = 2; n < 2000; n++) {
        slc_type nf    = SLC_TYPE(n);
        slc_type an_cf = -(a + nf - b) * (a + nf - SLC_TYPE(1.0));
        slc_type bn_cf = b - SLC_TYPE(2.0)*a - x - SLC_TYPE(2.0)*nf;
        Anm2 = Anm1; Bnm2 = Bnm1;
        Anm1 = An;   Bnm1 = Bn;
        An   = bn_cf*Anm1 + an_cf*Anm2;
        Bn   = bn_cf*Bnm1 + an_cf*Bnm2;
        if (FABS(An) > RECUR_BIG || FABS(Bn) > RECUR_BIG) {
            An /= RECUR_BIG; Bn /= RECUR_BIG;
            Anm1 /= RECUR_BIG; Bnm1 /= RECUR_BIG;
        }
        slc_type old_fn = fn;
        fn = An / Bn;
        if (FABS(old_fn / fn - SLC_TYPE(1.0)) < SLC_TYPE(10.0) * SLC_TYPE(SLC_EPSILON)) break;
    }
    return fn;
}

/* U(a,b,x) for integer a,b with b >= 1 and x > 0.
 * GSL reference: gsl/specfunc/hyperg_U.c : hyperg_U_int_bge1
 *
 * Recurrence (all a): U(ap−1) = (x+2ap−b)·U(ap) − ap·(1+ap−b)·U(ap+1)
 *
 * a < 0 : backward recurrence seeded at U(0)=1, U(−1)=x−b (no CF needed).
 * a > 0 : CF1 gives a·U(a+1)/U(a); backward recurrence normalised at
 *         a_target=max(0,b−1) where the closed form U(a,a+1,x)=x^(−a) applies.
 * SLC port diverges from GSL: the b≥2a+x forward-recursion branch is replaced
 * by the same CF-seeded backward recursion for GPU simplicity; may lose
 * accuracy when b >> 2a+x. */
DEVICE_FUNC slc_result slc_hyperg_U_int_bge1(int a, int b, slc_type x)
{
    if (a == 0)
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    if (a == -1) {
        slc_type val = x - SLC_TYPE(b);
        return SLC_RESULT(val,
            SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(FABS(SLC_TYPE(b))+FABS(x)+FABS(val)));
    }
    if (b == a + 1 && a > 0) {
        /* U(a,a+1,x) = x^(−a) — DLMF 13.6.4 */
        slc_type val = exp(-SLC_TYPE(a) * log(x));
        return SLC_RESULT(val, SLC_TYPE(SLC_EPSILON) * FABS(SLC_TYPE(a)) * FABS(val));
    }

    if (a < 0) {
        /* Backward recurrence U(-1)→U(-2)→…→U(a); always stable here. */
        slc_type Uap1 = SLC_TYPE(1.0);
        slc_type Ua   = x - SLC_TYPE(b);
        for (int ap = -1; ap > a; ap--) {
            slc_type apf  = SLC_TYPE(ap);
            slc_type Uam1 = apf*(SLC_TYPE(b)-apf-SLC_TYPE(1.0))*Uap1
                          + (x + SLC_TYPE(2.0)*apf - SLC_TYPE(b))*Ua;
            Uap1 = Ua;
            Ua   = Uam1;
        }
        return SLC_RESULT(Ua,
            SLC_TYPE(4.0)*SLC_TYPE(SLC_EPSILON)*SLC_TYPE(-a+1)*FABS(Ua));
    }

    /* a > 0: CF1-seeded backward recurrence, normalised at a_target. */
    int a_target;
    slc_type lnU_target;
    if (b < a + 1) {
        a_target   = b - 1;
        lnU_target = -SLC_TYPE(a_target) * log(x); /* U(b-1,b,x)=x^(-(b-1)) */
    } else {
        a_target   = 0;
        lnU_target = SLC_TYPE(0.0);                /* U(0,b,x)=1 */
    }

    slc_type ru   = slc_hyperg_U_CF1(SLC_TYPE(a), SLC_TYPE(b), x);
    slc_type Ua   = SLC_TYPE(1.0);
    slc_type Uap1 = ru / SLC_TYPE(a);
    for (int ap = a; ap > a_target; ap--) {
        slc_type apf  = SLC_TYPE(ap);
        slc_type Uam1 = -((SLC_TYPE(b) - SLC_TYPE(2.0)*apf - x)*Ua
                        + apf*(SLC_TYPE(1.0) + apf - SLC_TYPE(b))*Uap1);
        Uap1 = Ua;
        Ua   = Uam1;
    }
    slc_type val = exp(lnU_target) / Ua;
    return SLC_RESULT(val,
        SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(SLC_TYPE(a)+SLC_TYPE(1.0))*FABS(val));
}

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_U_int_r -- Tricomi confluent hypergeometric U(m; n; x)
 *                          with integer parameters m, n
 *
 * GSL reference: gsl/specfunc/hyperg_U.c : gsl_sf_hyperg_U_int_e
 *
 * U(m; n; x) = 1/Γ(m) ∫₀^∞ e^(−xt) t^(m−1) (1+t)^(n−m−1) dt,  x > 0
 *
 * Sub-cases:
 *   x ≤ 0           → NaN (U is real only for x > 0 with integer parameters)
 *   n ≤ 0           → reflection: x^(1−n)·U(1+m−n, 2−n, x)  [2−n ≥ 2]
 *   n ≥ 1           → slc_hyperg_U_int_bge1(m, n, x)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_U_int_r(bool compute_err, slc_int_type m, slc_int_type n, slc_type x)
{
    if (x <= SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    if (n <= 0) {
        /* Reflection: U(a,b,x) = x^(1−b)·U(1+a−b, 2−b, x);  2−n ≥ 2 ≥ 1 */
        slc_result sub = slc_hyperg_U_int_bge1(1 + m - n, 2 - n, x);
        slc_type   pre = pow(x, SLC_TYPE(1 - n));
        slc_type   val = pre * sub.x;
        slc_type   err = compute_err
                       ? FABS(pre) * sub.y
                         + SLC_TYPE(SLC_EPSILON)*FABS(SLC_TYPE(1-n))*FABS(val)
                       : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    slc_result r = slc_hyperg_U_int_bge1(m, n, x);
    if (!compute_err) r.y = SLC_TYPE(0.0);
    return r;
}

DEVICE_FUNC slc_type slc_sf_hyperg_U_int(slc_int_type m, slc_int_type n, slc_type x)
{
    return slc_sf_hyperg_U_int_r(false, m, n, x).x;
}

/* Power series ₀F₁(;c;x) = Σ xᵏ / ((c)_k k!).
 * term ratio: term_{k+1}/term_k = x / ((c+k)(k+1))
 * All terms are positive for x > 0 → no cancellation.
 * GSL reference: gsl/specfunc/hyperg_0F1.c (series used as fallback) */
DEVICE_FUNC slc_result slc_hyperg_0f1_series(slc_type c, slc_type x)
{
    const slc_type SUM_LARGE = SLC_TYPE(SLC_MAX) / SLC_TYPE(1024.0);
    slc_type sum   = SLC_TYPE(1.0);
    slc_type absum = SLC_TYPE(1.0);
    slc_type term  = SLC_TYPE(1.0);
    for (int k = 0; k < 10000; k++) {
        slc_type kf = SLC_TYPE(k);
        term  *= x / ((c + kf) * (kf + SLC_TYPE(1.0)));
        sum   += term;
        absum += FABS(term);
        if (absum >= SUM_LARGE) break;
        if (FABS(term) < SLC_TYPE(0.25) * SLC_TYPE(SLC_EPSILON) * FABS(sum)) break;
    }
    return SLC_RESULT(sum, SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * absum);
}

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_0F1_r -- Confluent hypergeometric limit function ₀F₁(;c;x)
 *
 * GSL reference: gsl/specfunc/hyperg_0F1.c : gsl_sf_hyperg_0F1_e
 *
 * ₀F₁(;c;x) = Σ_{k=0}^∞ xᵏ / ((c)_k k!)
 *           = Γ(c) · |x|^((1−c)/2) · I_{c−1}(2√x)   for x > 0
 *           = Γ(c) · (−x)^((1−c)/2) · J_{c−1}(2√(−x)) for x < 0
 *
 * Sub-cases:
 *   c = 0 or negative integer → singularity (NaN)
 *   x = 0 → 1
 *   x > 0 → series (all terms positive, no cancellation; slc_hyperg_0f1_series)
 *   x < 0, c a positive integer → Bessel Jₙ formula (avoids cancellation
 *     from alternating series for large |x|)
 *   x < 0, c non-integer → series (loses accuracy for |x| ≳ 20 in float,
 *     ≳ 100 in double; real-order Jᵥ not yet ported)
 *
 * SLC port diverges from GSL: x > 0 uses series instead of Bessel I
 * (identical accuracy; avoids float overflow of exp(lngamma(c)) for large c);
 * x < 0 non-integer c uses series instead of real-order Bessel J (stub).
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_0F1_r(bool compute_err, slc_type c, slc_type x)
{
    /* Singularity: c = 0 or c a non-positive integer */
    slc_type rintc = floor(c + SLC_TYPE(0.5));
    if (c == SLC_TYPE(0.0) ||
        (c < SLC_TYPE(0.0) && FABS(c - rintc) < SLC_TYPE(1000.0) * SLC_TYPE(SLC_EPSILON)))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    if (x == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));

    if (x > SLC_TYPE(0.0))
        return slc_hyperg_0f1_series(c, x);

    /* x < 0: check if c is a positive integer so integer-order J_n is usable */
    if (c >= SLC_TYPE(1.0) && FABS(c - rintc) < SLC_TYPE(1000.0) * SLC_TYPE(SLC_EPSILON)) {
        int    n      = INT(rintc) - 1;              /* n = c−1 ≥ 0           */
        slc_type lnpre = slc_sf_lngamma(false, c)
                       + SLC_TYPE(0.5) * (SLC_TYPE(1.0) - c) * log(-x);
        slc_type bess  = slc_sf_bessel_Jn(n, SLC_TYPE(2.0) * sqrt(-x));
        slc_type val   = exp(lnpre) * bess;
        slc_type err   = compute_err
                       ? SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON) * FABS(val)
                       : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* x < 0, non-integer c: series (real-order Jᵥ not yet ported) */
    return slc_hyperg_0f1_series(c, x);
}
DEVICE_FUNC slc_type slc_sf_hyperg_0F1(slc_type c, slc_type x) { return slc_sf_hyperg_0F1_r(false, c, x).x; }

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_1F1_r -- Kummer confluent hypergeometric M(a; b; x)
 *
 * GSL reference: gsl/specfunc/hyperg_1F1.c : gsl_sf_hyperg_1F1_e
 *
 * M(a; b; x) = Σ_{k=0}^∞ (a)_k xᵏ / ((b)_k k!)
 *
 * Case map (matches GSL dispatcher structure):
 *   x=0, b=0, a=0, a=b        — trivial identities
 *   a_int && b_int             — delegate to slc_sf_hyperg_1F1_int_r
 *   b_int && b<0               — NaN (uncancelled pole in (b)_k)
 *   a_int && a<0               — polynomial via slc_hyperg_1f1_negpoly
 *   bma_int && bma<0           — Kummer + polynomial (e^x M(bma; b; -x))
 *   b>0, a<0                   — Kummer + series (GSL: hyperg_1F1_ab_pos on b-a)
 *   b>0, a>0                   — direct series
 *   b<0, a>0                   — Kummer + series (GSL: hyperg_1F1_ab_neg on b-a)
 *   b<0, a<0, x<0              — Kummer + series
 *   b<0, a<0, x>0              — direct series
 *
 * Omitted GSL paths: asymptotic expansions for large |x| (require 2F0/U,
 * not yet ported), Laguerre representation for a_negint with b>0 (requires
 * slc_sf_laguerre_n, not yet ported).
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_1F1_r(bool compute_err, slc_type a, slc_type b, slc_type x)
{
    /* use tighter threshold than 1000*eps to avoid mis-classifying b near 0 */
    const slc_type EPS_INT = SLC_TYPE(10.0) * SLC_TYPE(SLC_EPSILON);

    /* trivial / polar cases */
    if (x == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    if (b == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    if (a == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    if (a == b) {
        slc_type ex = slc_sf_exp(x);
        return SLC_RESULT(ex, compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(ex) : SLC_TYPE(0.0));
    }

    /* near-integer classification */
    slc_type rinta   = floor(a           + SLC_TYPE(0.5));
    slc_type rintb   = floor(b           + SLC_TYPE(0.5));
    slc_type rintbma = floor((b - a)     + SLC_TYPE(0.5));
    bool a_int   = FABS(a       - rinta)   < EPS_INT;
    bool b_int   = FABS(b       - rintb)   < EPS_INT;
    bool bma_int = FABS((b - a) - rintbma) < EPS_INT;

    /* delegate both-integer case */
    if (a_int && b_int)
        return slc_sf_hyperg_1F1_int_r(compute_err, INT(rinta), INT(rintb), x);

    /* b negative integer: uncancelled singularity in (b)_k */
    if (b_int && b < SLC_TYPE(-0.1))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    /* a negative integer: M(a;b;x) is a terminating polynomial in x */
    if (a_int && a < SLC_TYPE(-0.1))
        return slc_hyperg_1f1_negpoly(-INT(rinta), b, x);

    /* b-a negative integer: Kummer → e^x M(b−a; b; −x) = terminating polynomial */
    if (bma_int && rintbma < SLC_TYPE(-0.1)) {
        slc_result sub = slc_hyperg_1f1_negpoly(-INT(rintbma), b, -x);
        slc_type ex = slc_sf_exp(x), val = ex * sub.x;
        slc_type err = compute_err
            ? FABS(ex) * sub.y + SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* b > 0 paths */
    if (b > SLC_TYPE(0.0)) {
        if (a < SLC_TYPE(0.0)) {
            /* Kummer: M(a;b;x) = e^x M(b−a;b;−x); b−a > b > 0 → positive parameter */
            slc_result sub = slc_hyperg_1f1_series(b - a, b, -x);
            slc_type ex = slc_sf_exp(x), val = ex * sub.x;
            slc_type err = compute_err
                ? FABS(ex) * sub.y + SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        }
        /* a > 0, b > 0: direct series */
        return slc_hyperg_1f1_series(a, b, x);
    }

    /* b < 0 paths (b is non-integer by earlier check) */
    if (a > SLC_TYPE(0.0)) {
        /* a > 0, b < 0: Kummer → e^x M(b−a; b; −x) */
        slc_result sub = slc_hyperg_1f1_series(b - a, b, -x);
        slc_type ex = slc_sf_exp(x), val = ex * sub.x;
        slc_type err = compute_err
            ? FABS(ex) * sub.y + SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    /* a < 0, b < 0: Kummer for x<0 (transforms −x>0, less cancellation) */
    if (x < SLC_TYPE(0.0)) {
        slc_result sub = slc_hyperg_1f1_series(b - a, b, -x);
        slc_type ex = slc_sf_exp(x), val = ex * sub.x;
        slc_type err = compute_err
            ? FABS(ex) * sub.y + SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    /* a < 0, b < 0, x > 0: direct series */
    return slc_hyperg_1f1_series(a, b, x);
}
DEVICE_FUNC slc_type slc_sf_hyperg_1F1(slc_type a, slc_type b, slc_type x) { return slc_sf_hyperg_1F1_r(false, a, b, x).x; }

/* -------------------------------------------------------------------------
 * slc_hyperg_U_kummer -- Kummer connection formula for U(a;b;x), b non-integer
 *
 * DLMF 13.2.42:
 *   U(a,b,x) = Γ(1−b)/Γ(1+a−b) · M(a;b;x)  +  Γ(b−1)/Γ(a) · x^(1−b) · M(1+a−b; 2−b; x)
 *
 * Gamma ratios computed in log space via slc_sf_lngamma_sgn to avoid overflow.
 * When a denominator Γ → ∞ (non-positive integer argument), the exponent
 * subtraction gives −∞ → exp = 0, so that term vanishes automatically.
 *
 * Preconditions: b not an integer, x > 0, a not a negative integer.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_hyperg_U_kummer(bool compute_err, slc_type a, slc_type b, slc_type x)
{
    /* ln|Γ| and sign for each of the four gamma arguments */
    slc_vec2_type lsgn_1mb  = slc_sf_lngamma_sgn(SLC_TYPE(1.0) - b);        /* Γ(1-b)   */
    slc_vec2_type lsgn_1amb = slc_sf_lngamma_sgn(SLC_TYPE(1.0) + a - b);    /* Γ(1+a-b) */
    slc_vec2_type lsgn_bm1  = slc_sf_lngamma_sgn(b - SLC_TYPE(1.0));        /* Γ(b-1)   */
    slc_vec2_type lsgn_a    = slc_sf_lngamma_sgn(a);                        /* Γ(a)     */

    slc_result M1 = slc_sf_hyperg_1F1_r(compute_err, a, b, x);
    slc_result M2 = slc_sf_hyperg_1F1_r(compute_err, SLC_TYPE(1.0)+a-b, SLC_TYPE(2.0)-b, x);

    /* c1 = Γ(1-b)/Γ(1+a-b) in log space */
    slc_type c1 = lsgn_1mb.y * lsgn_1amb.y * exp(lsgn_1mb.x - lsgn_1amb.x);
    /* c2 = Γ(b-1)/Γ(a) in log space; x^(1-b) absorbed */
    slc_type xpow = pow(x, SLC_TYPE(1.0) - b);
    slc_type c2   = lsgn_bm1.y * lsgn_a.y * exp(lsgn_bm1.x - lsgn_a.x);

    slc_type T1  = c1 * M1.x;
    slc_type T2  = c2 * xpow * M2.x;
    slc_type val = T1 + T2;
    slc_type err = compute_err
        ? FABS(c1)*M1.y + FABS(c2)*FABS(xpow)*M2.y + SLC_TYPE(4.0)*SLC_TYPE(SLC_EPSILON)*FABS(val)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_U_r -- Tricomi confluent hypergeometric U(a; b; x)
 *
 * GSL reference: gsl/specfunc/hyperg_U.c : gsl_sf_hyperg_U_e10_e
 *
 * U(a; b; x) = 1/Γ(a) ∫₀^∞ e^(−xt) t^(a−1) (1+t)^(b−a−1) dt,  x > 0
 *
 * Case map (matches GSL dispatcher):
 *   x < 0                      — NaN (complex for non-integer b, unimplemented)
 *   a = 0                      — 1
 *   x = 0, b ≥ 1               — NaN (domain error)
 *   x = 0, b < 1               — Γ(1−b)/Γ(1+a−b)  (GSL: hyperg_U_origin)
 *   |b − (a+1)| < eps          — x^(−a)  (DLMF 13.6.4)
 *   a_int && b_int             — slc_sf_hyperg_U_int_r
 *   b_int && !a_int            — NaN  (Kummer degenerates; limit unimplemented)
 *   a_int && a < 0             — GSL: (−1)^n n! L_n^(b−1)(x)  (slc_sf_laguerre_n_r)
 *   general (b non-integer)    — slc_hyperg_U_kummer
 *
 * Omitted GSL paths: asymptotic for large x (requires 2F0, not yet ported),
 * three-term recurrence on a (would handle integer b with non-integer a).
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_U_r(bool compute_err, slc_type a, slc_type b, slc_type x)
{
    const slc_type EPS_INT = SLC_TYPE(10.0) * SLC_TYPE(SLC_EPSILON);

    /* x < 0: U(a,b,x) is complex for non-integer b; integer path not implemented */
    if (x < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    /* a = 0: U(0,b,x) = 1 */
    if (a == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));

    /* x = 0 special cases */
    if (x == SLC_TYPE(0.0)) {
        if (b >= SLC_TYPE(1.0))
            return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* domain error */
        /* U(a,b,0) = Γ(1-b)/Γ(1+a-b) for b < 1 (GSL: hyperg_U_origin) */
        slc_vec2_type lsgn_1mb  = slc_sf_lngamma_sgn(SLC_TYPE(1.0) - b);
        slc_vec2_type lsgn_1amb = slc_sf_lngamma_sgn(SLC_TYPE(1.0) + a - b);
        slc_type val = lsgn_1mb.y * lsgn_1amb.y * exp(lsgn_1mb.x - lsgn_1amb.x);
        return SLC_RESULT(val, compute_err ? SLC_TYPE(4.0)*SLC_TYPE(SLC_EPSILON)*FABS(val) : SLC_TYPE(0.0));
    }

    /* DLMF 13.6.4: U(a, a+1, x) = x^(−a) for any real a, x > 0 */
    if (FABS(b - a - SLC_TYPE(1.0)) < EPS_INT) {
        slc_type val = exp(-a * log(x));
        return SLC_RESULT(val, compute_err ? FABS(a)*SLC_TYPE(SLC_EPSILON)*FABS(val) : SLC_TYPE(0.0));
    }

    /* near-integer classification */
    slc_type rinta = floor(a + SLC_TYPE(0.5));
    slc_type rintb = floor(b + SLC_TYPE(0.5));
    bool a_int = FABS(a - rinta) < EPS_INT;
    bool b_int = FABS(b - rintb) < EPS_INT;

    /* delegate both-integer case */
    if (a_int && b_int)
        return slc_sf_hyperg_U_int_r(compute_err, INT(rinta), INT(rintb), x);

    /* integer b, non-integer a: Kummer degenerates; limit unimplemented */
    if (b_int)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    /* a negative integer: GSL hyperg_U_bge1  U(-n,b,x) = (-1)^n n! L_n^(b-1)(x) */
    if (a_int && a < SLC_TYPE(-0.5)) {
        int n = -INT(rinta);                                        /* n > 0 */
        slc_type sgn    = SLC_IS_ODD(n) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);
        slc_type lnfact = slc_sf_lngamma(false, SLC_TYPE(n) + SLC_TYPE(1.0)); /* ln(n!) */
        slc_result L    = slc_sf_laguerre_n_r(compute_err, n, b - SLC_TYPE(1.0), x);
        slc_type scale  = sgn * exp(lnfact);
        slc_type val    = scale * L.x;
        slc_type err    = compute_err
            ? FABS(scale)*L.y + SLC_TYPE(SLC_EPSILON)*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* general case: non-integer b, x > 0 → Kummer connection formula */
    return slc_hyperg_U_kummer(compute_err, a, b, x);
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
    if (x < SLC_TYPE(0.0)) {
        /* 2F0(a,b,x) = (-1/x)^a U(a, 1+a-b, -1/x);  -1/x > 0 */
        slc_type inv_x = SLC_TYPE(-1.0) / x;
        slc_type pre   = pow(inv_x, a);
        slc_result U   = slc_sf_hyperg_U_r(compute_err, a, SLC_TYPE(1.0)+a-b, inv_x);
        slc_type val   = pre * U.x;
        slc_type err   = compute_err
            ? SLC_TYPE(SLC_EPSILON)*FABS(val) + pre*U.y : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    if (x == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    /* x > 0: series diverges, asymptotic unimplemented */
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
}
DEVICE_FUNC slc_type slc_sf_hyperg_2F0(slc_type a, slc_type b, slc_type x) { return slc_sf_hyperg_2F0_r(false, a, b, x).x; }

/* ---- 2F1 private helpers ------------------------------------------------ */

/* (1-x)^p via log space; Taylor expansion of log(1-x) for small x */
DEVICE_FUNC slc_result slc_hyperg_2f1_pow_omx(bool compute_err, slc_type x, slc_type p)
{
    slc_type ln_omx = FABS(x) < SLC_TYPE(1.0e-3)
        ? -x*(SLC_TYPE(1.0) + x*(SLC_TYPE(0.5) + x*(SLC_TYPE(1.0/3.0) + x*(SLC_TYPE(0.25) + x*SLC_TYPE(0.2)))))
        : log(SLC_TYPE(1.0) - x);
    slc_type ln_res = p * ln_omx;
    slc_type val = exp(ln_res);
    slc_type err = compute_err ? FABS(ln_res)*SLC_TYPE(SLC_EPSILON)*FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* Gauss 2F1 series: Σ (a)_k (b)_k x^k / ((c)_k k!)
 * GSL: hyperg_2F1_series */
DEVICE_FUNC slc_result slc_hyperg_2f1_series(bool compute_err, slc_type a, slc_type b, slc_type c, slc_type x)
{
    slc_type sum_pos = SLC_TYPE(1.0), sum_neg = SLC_TYPE(0.0);
    slc_type del_pos = SLC_TYPE(1.0), del_neg = SLC_TYPE(0.0);
    slc_type del = SLC_TYPE(1.0), del_prev = SLC_TYPE(1.0);
    slc_type k = SLC_TYPE(0.0);
    for (int i = 1; i <= 10000; i++) {
        del_prev = del;
        del *= (a + k)*(b + k) / ((c + k)*(k + SLC_TYPE(1.0))) * x;
        if (del > SLC_TYPE(0.0)) {
            del_pos = del;  sum_pos += del;
        } else if (del == SLC_TYPE(0.0)) {
            break; /* exact termination (a or b was a negative integer) */
        } else {
            del_neg = -del; sum_neg -= del;
        }
        slc_type sum = sum_pos - sum_neg;
        if (sum != SLC_TYPE(0.0)
                && FABS(del_prev / sum) < SLC_TYPE(SLC_EPSILON)
                && FABS(del      / sum) < SLC_TYPE(SLC_EPSILON)) break;
        k += SLC_TYPE(1.0);
    }
    slc_type val = sum_pos - sum_neg;
    slc_type err = compute_err
        ? del_pos + del_neg
          + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(sum_pos + sum_neg)
          + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(SLC_TYPE(2.0)*sqrt(k) + SLC_TYPE(1.0))*FABS(val)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* Luke's rational approximation; converges well for x < 0.
 * GSL: hyperg_2F1_luke (operates internally on -xin = positive) */
DEVICE_FUNC slc_result slc_hyperg_2f1_luke(bool compute_err, slc_type a, slc_type b, slc_type c, slc_type xin)
{
    const slc_type RECUR_BIG = sqrt(SLC_TYPE(SLC_MAX));
    slc_type x  = -xin;
    slc_type x3 = x*x*x;
    slc_type t0 = a*b/c;
    slc_type t1 = (a+SLC_TYPE(1.0))*(b+SLC_TYPE(1.0))/(SLC_TYPE(2.0)*c);
    slc_type t2 = (a+SLC_TYPE(2.0))*(b+SLC_TYPE(2.0))/(SLC_TYPE(2.0)*(c+SLC_TYPE(1.0)));
    slc_type F = SLC_TYPE(1.0), prec = SLC_TYPE(0.0);
    slc_type Bnm3 = SLC_TYPE(1.0);
    slc_type Bnm2 = SLC_TYPE(1.0) + t1*x;
    slc_type Bnm1 = SLC_TYPE(1.0) + t2*x*(SLC_TYPE(1.0) + t1*SLC_TYPE(1.0/3.0)*x);
    slc_type Anm3 = SLC_TYPE(1.0);
    slc_type Anm2 = Bnm2 - t0*x;
    slc_type Anm1 = Bnm1 - t0*(SLC_TYPE(1.0)+t2*x)*x + t0*t1*(c/(c+SLC_TYPE(1.0)))*x*x;
    for (int n = 3; n < 10000; n++) {
        slc_type nf    = SLC_TYPE(n);
        slc_type npam1 = nf+a-SLC_TYPE(1.0); slc_type npbm1 = nf+b-SLC_TYPE(1.0);
        slc_type npcm1 = nf+c-SLC_TYPE(1.0); slc_type npam2 = nf+a-SLC_TYPE(2.0);
        slc_type npbm2 = nf+b-SLC_TYPE(2.0); slc_type npcm2 = nf+c-SLC_TYPE(2.0);
        slc_type tnm1 = SLC_TYPE(2.0)*nf-SLC_TYPE(1.0);
        slc_type tnm3 = SLC_TYPE(2.0)*nf-SLC_TYPE(3.0);
        slc_type tnm5 = SLC_TYPE(2.0)*nf-SLC_TYPE(5.0);
        slc_type n2 = nf*nf;
        slc_type F1 = (SLC_TYPE(3.0)*n2 + (a+b-SLC_TYPE(6.0))*nf + SLC_TYPE(2.0)-a*b-SLC_TYPE(2.0)*(a+b)) / (SLC_TYPE(2.0)*tnm3*npcm1);
        slc_type F2 = -(SLC_TYPE(3.0)*n2-(a+b+SLC_TYPE(6.0))*nf+SLC_TYPE(2.0)-a*b)*npam1*npbm1 / (SLC_TYPE(4.0)*tnm1*tnm3*npcm2*npcm1);
        slc_type F3 = npam2*npam1*npbm2*npbm1*(nf-a-SLC_TYPE(2.0))*(nf-b-SLC_TYPE(2.0)) / (SLC_TYPE(8.0)*tnm3*tnm3*tnm5*(nf+c-SLC_TYPE(3.0))*npcm2*npcm1);
        slc_type E  = -npam1*npbm1*(nf-c-SLC_TYPE(1.0)) / (SLC_TYPE(2.0)*tnm3*npcm2*npcm1);
        slc_type An = (SLC_TYPE(1.0)+F1*x)*Anm1 + (E+F2*x)*x*Anm2 + F3*x3*Anm3;
        slc_type Bn = (SLC_TYPE(1.0)+F1*x)*Bnm1 + (E+F2*x)*x*Bnm2 + F3*x3*Bnm3;
        slc_type r  = An/Bn;
        prec = FABS((F - r)/F);
        F = r;
        if (prec < SLC_TYPE(SLC_EPSILON)) break;
        if (FABS(An) > RECUR_BIG || FABS(Bn) > RECUR_BIG) {
            An/=RECUR_BIG; Bn/=RECUR_BIG; Anm1/=RECUR_BIG; Bnm1/=RECUR_BIG;
            Anm2/=RECUR_BIG; Bnm2/=RECUR_BIG; Anm3/=RECUR_BIG; Bnm3/=RECUR_BIG;
        } else if (FABS(An) < SLC_TYPE(1.0)/RECUR_BIG || FABS(Bn) < SLC_TYPE(1.0)/RECUR_BIG) {
            An*=RECUR_BIG; Bn*=RECUR_BIG; Anm1*=RECUR_BIG; Bnm1*=RECUR_BIG;
            Anm2*=RECUR_BIG; Bnm2*=RECUR_BIG; Anm3*=RECUR_BIG; Bnm3*=RECUR_BIG;
        }
        Bnm3=Bnm2; Bnm2=Bnm1; Bnm1=Bn;
        Anm3=Anm2; Anm2=Anm1; Anm1=An;
    }
    slc_type val = F;
    slc_type err = compute_err
        ? SLC_TYPE(2.0)*prec*FABS(F)
          + SLC_TYPE(8.0)*(FABS(a)+FABS(b)+SLC_TYPE(1.0))*SLC_TYPE(SLC_EPSILON)*FABS(F)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* Reflection formula for x ∈ [0.5, 1): two-term connection in (1-x).
 * GSL: hyperg_2F1_reflect */
DEVICE_FUNC slc_result slc_hyperg_2f1_reflect(bool compute_err, slc_type a, slc_type b, slc_type c, slc_type x)
{
    slc_type d = c - a - b;
    slc_type intd_f  = floor(d + SLC_TYPE(0.5));
    int      intd    = INT(intd_f);
    bool     d_int   = FABS(d - intd_f) < SLC_TYPE(1000.0)*SLC_TYPE(SLC_EPSILON);
    slc_type ln_omx  = log(SLC_TYPE(1.0) - x);

    if (d_int) {
        /* integer d: F1 (finite polynomial) + (-1)^d F2 (psi-series) */
        slc_type ad = FABS(intd_f);                    /* |d| as float */
        int      iad = abs(intd);                      /* |d| as int   */
        slc_type d1 = d >= SLC_TYPE(0.0) ? d           : SLC_TYPE(0.0);
        slc_type d2 = d >= SLC_TYPE(0.0) ? SLC_TYPE(0.0) : d;

        slc_vec2_type sg_c = slc_sf_lngamma_sgn(c);

        /* ---- F1: Σ_{k=0}^{|d|-1} (a+d2)_k (b+d2)_k (1-x)^k / ((1+d2)_k k!) ---- */
        slc_type F1_val = SLC_TYPE(0.0), F1_err = SLC_TYPE(0.0);
        if (iad > 0) {
            slc_vec2_type sg_ad1 = slc_sf_lngamma_sgn(a + d1);
            slc_vec2_type sg_bd1 = slc_sf_lngamma_sgn(b + d1);
            slc_type lnG_ad  = slc_sf_lngamma(false, ad);   /* Γ(|d|) > 0 */
            slc_type ln_pre1 = lnG_ad + sg_c.x + d2*ln_omx - sg_ad1.x - sg_bd1.x;
            slc_type sgn1    = sg_c.y * sg_ad1.y * sg_bd1.y; /* Γ(|d|) > 0 */
            slc_type sum1 = SLC_TYPE(1.0), term = SLC_TYPE(1.0);
            for (int i = 1; i < iad && i < 10000; i++) {
                slc_type fi = SLC_TYPE(i);
                term *= (a+d2+fi-SLC_TYPE(1.0))*(b+d2+fi-SLC_TYPE(1.0))
                      / ((SLC_TYPE(1.0)+d2+fi-SLC_TYPE(1.0))*fi) * (SLC_TYPE(1.0)-x);
                sum1 += term;
            }
            F1_val = sgn1 * exp(ln_pre1) * sum1;
            F1_err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(sum1) * exp(ln_pre1) : SLC_TYPE(0.0);
        }

        /* ---- F2: Σ_{j=0}^∞ fact_j · psi_j · (1-x)^j  (psi = digamma combination) ---- */
        slc_type F2_val = SLC_TYPE(0.0), F2_err = SLC_TYPE(0.0);
        {
            slc_vec2_type sg_ad2 = slc_sf_lngamma_sgn(a + d2);
            slc_vec2_type sg_bd2 = slc_sf_lngamma_sgn(b + d2);
            slc_type ln_pre2 = sg_c.x + d1*ln_omx - sg_ad2.x - sg_bd2.x;
            slc_type sgn2    = sg_c.y * sg_ad2.y * sg_bd2.y;
            /* initial psi_val = ψ(1) + ψ(1+|d|) − ψ(a+d1) − ψ(b+d1) − ln(1−x) */
            slc_type psi_val = -SLC_TYPE(0.5772156649015329)
                             + slc_sf_psi(SLC_TYPE(1.0) + ad)
                             - slc_sf_psi(a + d1) - slc_sf_psi(b + d1) - ln_omx;
            slc_type fact = SLC_TYPE(1.0), sum2 = psi_val;
            for (int j = 1; j < 2000; j++) {
                slc_type fj = SLC_TYPE(j);
                psi_val += SLC_TYPE(1.0)/fj + SLC_TYPE(1.0)/(ad+fj)
                         - SLC_TYPE(1.0)/(a+d1+fj-SLC_TYPE(1.0))
                         - SLC_TYPE(1.0)/(b+d1+fj-SLC_TYPE(1.0));
                fact *= (a+d1+fj-SLC_TYPE(1.0))*(b+d1+fj-SLC_TYPE(1.0))
                      / ((ad+fj)*fj) * (SLC_TYPE(1.0)-x);
                slc_type delta = fact * psi_val;
                sum2 += delta;
                if (FABS(delta) < SLC_TYPE(SLC_EPSILON)*FABS(sum2)) break;
            }
            F2_val = sgn2 * exp(ln_pre2) * sum2;
            F2_err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(sum2) * exp(ln_pre2) : SLC_TYPE(0.0);
        }

        slc_type sgn_2 = SLC_IS_ODD(intd) ? SLC_TYPE(-1.0) : SLC_TYPE(1.0);
        slc_type val   = F1_val + sgn_2 * F2_val;
        slc_type err   = compute_err
            ? F1_err + F2_err
              + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(FABS(F1_val)+FABS(F2_val))
              + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else {
        /* non-integer d: standard two-term connection
         *   2F1(a,b;c;x) = pre1 · 2F1(a,b;1-d;1-x)  +  pre2·(1-x)^d · 2F1(c-a,c-b;1+d;1-x)
         *   pre1 = Γ(c)Γ(d)/(Γ(c-a)Γ(c-b))
         *   pre2 = Γ(c)Γ(-d)/(Γ(a)Γ(b))
         * Terms whose denominator Γ has a pole (→ ∞) vanish automatically via exp(finite-∞)=0. */
        slc_vec2_type sg_c   = slc_sf_lngamma_sgn(c);
        slc_vec2_type sg_d   = slc_sf_lngamma_sgn(d);
        slc_vec2_type sg_md  = slc_sf_lngamma_sgn(-d);
        slc_vec2_type sg_1ca = slc_sf_lngamma_sgn(c - a);
        slc_vec2_type sg_1cb = slc_sf_lngamma_sgn(c - b);
        slc_vec2_type sg_2a  = slc_sf_lngamma_sgn(a);
        slc_vec2_type sg_2b  = slc_sf_lngamma_sgn(b);

        slc_type ln_max  = log(SLC_TYPE(SLC_MAX));
        slc_type ln_pre1 = sg_c.x + sg_d.x  - sg_1ca.x - sg_1cb.x;
        slc_type ln_pre2 = sg_c.x + sg_md.x - sg_2a.x  - sg_2b.x + d*ln_omx;
        if (ln_pre1 > ln_max || ln_pre2 > ln_max)
            return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

        slc_type pre1 = sg_c.y * sg_d.y  * sg_1ca.y * sg_1cb.y * exp(ln_pre1);
        slc_type pre2 = sg_c.y * sg_md.y * sg_2a.y  * sg_2b.y  * exp(ln_pre2);

        slc_result F1 = slc_hyperg_2f1_series(compute_err,   a,   b, SLC_TYPE(1.0)-d, SLC_TYPE(1.0)-x);
        slc_result F2 = slc_hyperg_2f1_series(compute_err, c-a, c-b, SLC_TYPE(1.0)+d, SLC_TYPE(1.0)-x);

        slc_type val = pre1*F1.x + pre2*F2.x;
        slc_type err = compute_err
            ? FABS(pre1)*F1.y + FABS(pre2)*F2.y
              + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(FABS(pre1*F1.x)+FABS(pre2*F2.x))
              + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_2F1_r -- Gauss hypergeometric ₂F₁(a, b; c; x),  |x| < 1
 *
 * GSL reference: gsl/specfunc/hyperg_2F1.c : gsl_sf_hyperg_2F1_e
 *
 * ₂F₁(a,b;c;x) = Σ_{k=0}^∞ (a)_k(b)_k / ((c)_k k!) xᵏ
 *
 * Helpers (all ported from GSL):
 *   slc_hyperg_2f1_pow_omx  — (1-x)^p via log
 *   slc_hyperg_2f1_series   — Gauss power series (GSL: hyperg_2F1_series)
 *   slc_hyperg_2f1_luke     — Luke rational approximation (GSL: hyperg_2F1_luke)
 *   slc_hyperg_2f1_reflect  — reflection formula (GSL: hyperg_2F1_reflect)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_2F1_r(bool compute_err, slc_type a, slc_type b, slc_type c, slc_type x)
{
    const slc_type EPS = SLC_TYPE(1000.0) * SLC_TYPE(SLC_EPSILON);
    slc_type d = c - a - b;

    slc_type rinta = floor(a + SLC_TYPE(0.5));
    slc_type rintb = floor(b + SLC_TYPE(0.5));
    slc_type rintc = floor(c + SLC_TYPE(0.5));
    bool a_neg_int = a < SLC_TYPE(0.0) && FABS(a - rinta) < EPS;
    bool b_neg_int = b < SLC_TYPE(0.0) && FABS(b - rintb) < EPS;
    bool c_neg_int = c < SLC_TYPE(0.0) && FABS(c - rintc) < EPS;

    /* x ≈ 1 and d > 0: Gauss theorem  2F1(a,b;c;1) = Γ(c)Γ(d)/(Γ(c-a)Γ(c-b)) */
    if (FABS(x - SLC_TYPE(1.0)) < EPS && d > SLC_TYPE(0.0) && c != SLC_TYPE(0.0) && !c_neg_int) {
        slc_vec2_type sg_c   = slc_sf_lngamma_sgn(c);
        slc_vec2_type sg_cab = slc_sf_lngamma_sgn(d);       /* Γ(c-a-b) = Γ(d) */
        slc_vec2_type sg_ca  = slc_sf_lngamma_sgn(c - a);
        slc_vec2_type sg_cb  = slc_sf_lngamma_sgn(c - b);
        slc_type ln_val = sg_c.x + sg_cab.x - sg_ca.x - sg_cb.x;
        slc_type sgn    = sg_c.y * sg_cab.y * sg_ca.y * sg_cb.y;
        slc_type val    = sgn * exp(ln_val);
        slc_type err    = compute_err ? SLC_TYPE(4.0)*SLC_TYPE(SLC_EPSILON)*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* domain: |x| must be < 1  (after x≈1 special case) */
    if (x < SLC_TYPE(-1.0) || x >= SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    /* c negative integer: requires a or b to terminate the series before the pole */
    if (c_neg_int) {
        if (!((a_neg_int && a > c + SLC_TYPE(0.1)) || (b_neg_int && b > c + SLC_TYPE(0.1))))
            return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    }

    /* c ≈ b: 2F1(a,b;b;x) = (1-x)^(-a);  c ≈ a: 2F1(a,b;a;x) = (1-x)^(-b) */
    if (FABS(c - b) < EPS || FABS(c - a) < EPS)
        return slc_hyperg_2f1_pow_omx(compute_err, x, d);

    /* all non-negative and not too close to 1: safe positive-definite series */
    if (a >= SLC_TYPE(0.0) && b >= SLC_TYPE(0.0) && c >= SLC_TYPE(0.0)
            && x >= SLC_TYPE(0.0) && x < SLC_TYPE(0.995))
        return slc_hyperg_2f1_series(compute_err, a, b, c, x);

    /* moderate a, b (< 10): use series or reflection depending on x */
    if (FABS(a) < SLC_TYPE(10.0) && FABS(b) < SLC_TYPE(10.0)) {
        if (a_neg_int)
            return slc_hyperg_2f1_series(compute_err, rinta, b, c, x);
        if (b_neg_int)
            return slc_hyperg_2f1_series(compute_err, a, rintb, c, x);
        if (x < SLC_TYPE(-0.25))
            return slc_hyperg_2f1_luke(compute_err, a, b, c, x);
        else if (x < SLC_TYPE(0.5) || FABS(c) > SLC_TYPE(10.0))
            return slc_hyperg_2f1_series(compute_err, a, b, c, x);
        else
            return slc_hyperg_2f1_reflect(compute_err, a, b, c, x);
    }

    /* large a or b: reassign so bp is the larger */
    slc_type ap = FABS(a) > FABS(b) ? b : a;
    slc_type bp = FABS(a) > FABS(b) ? a : b;

    if (x < SLC_TYPE(0.0))
        return slc_hyperg_2f1_luke(compute_err, a, b, c, x);
    if (max(FABS(ap), SLC_TYPE(1.0)) * FABS(bp) * FABS(x) < SLC_TYPE(2.0)*FABS(c))
        return slc_hyperg_2f1_series(compute_err, a, b, c, x);
    if (FABS(bp*bp*x*x) < SLC_TYPE(0.001)*FABS(bp) && FABS(ap) < SLC_TYPE(10.0)) {
        /* large-b asymptotic: 2F1(a,b;c;x) ≈ 1F1(a;c;b*x) */
        slc_result r = slc_sf_hyperg_1F1_r(compute_err, ap, c, bp*x);
        if (compute_err) r.y += SLC_TYPE(0.001)*FABS(r.x);
        return r;
    }

    /* give up */
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
}
DEVICE_FUNC slc_type slc_sf_hyperg_2F1(slc_type a, slc_type b, slc_type c, slc_type x) { return slc_sf_hyperg_2F1_r(false, a, b, c, x).x; }

/* ---- 2F1_conj private helpers ------------------------------------------ */

/* Gauss series for conjugate-pair 2F1.
 * Term multiplier: (aR+k)²+aI² (product of conjugate factors) stays real.
 * GSL: hyperg_2F1_conj_series */
DEVICE_FUNC slc_result slc_hyperg_2f1_conj_series(bool compute_err, slc_type aR, slc_type aI, slc_type c, slc_type x)
{
    slc_type sum_pos = SLC_TYPE(1.0), sum_neg = SLC_TYPE(0.0);
    slc_type del_pos = SLC_TYPE(1.0), del_neg = SLC_TYPE(0.0);
    slc_type del = SLC_TYPE(1.0);
    slc_type k   = SLC_TYPE(0.0);
    for (int i = 1; i <= 30000; i++) {
        del *= ((aR+k)*(aR+k) + aI*aI) / ((k + SLC_TYPE(1.0))*(c + k)) * x;
        if (del >= SLC_TYPE(0.0)) {
            del_pos = del;  sum_pos += del;
        } else {
            del_neg = -del; sum_neg -= del;
        }
        slc_type sum = sum_pos - sum_neg;
        if (sum != SLC_TYPE(0.0) && (del_pos + del_neg)/FABS(sum) < SLC_TYPE(SLC_EPSILON)) break;
        k += SLC_TYPE(1.0);
    }
    slc_type val = sum_pos - sum_neg;
    slc_type err = compute_err
        ? del_pos + del_neg
          + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(sum_pos + sum_neg)
          + SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(SLC_TYPE(2.0)*sqrt(k) + SLC_TYPE(1.0))*FABS(val)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* Luke's rational approximation for conjugate-pair 2F1.
 * GSL: hyperg_2F1_conj_luke */
DEVICE_FUNC slc_result slc_hyperg_2f1_conj_luke(bool compute_err, slc_type aR, slc_type aI, slc_type c, slc_type xin)
{
    const slc_type RECUR_BIG = sqrt(SLC_TYPE(SLC_MAX));
    slc_type x  = -xin;
    slc_type x3 = x*x*x;
    slc_type atimesb = aR*aR + aI*aI;   /* |a|² = a·b for conjugate pair */
    slc_type apb     = SLC_TYPE(2.0)*aR; /* a+b = 2 Re(a) */
    slc_type t0 = atimesb/c;
    slc_type t1 = (atimesb +     apb + SLC_TYPE(1.0))/(SLC_TYPE(2.0)*c);
    slc_type t2 = (atimesb + SLC_TYPE(2.0)*apb + SLC_TYPE(4.0))/(SLC_TYPE(2.0)*(c+SLC_TYPE(1.0)));
    slc_type F = SLC_TYPE(1.0), prec = SLC_TYPE(0.0);
    slc_type Bnm3 = SLC_TYPE(1.0);
    slc_type Bnm2 = SLC_TYPE(1.0) + t1*x;
    slc_type Bnm1 = SLC_TYPE(1.0) + t2*x*(SLC_TYPE(1.0) + t1*SLC_TYPE(1.0/3.0)*x);
    slc_type Anm3 = SLC_TYPE(1.0);
    slc_type Anm2 = Bnm2 - t0*x;
    slc_type Anm1 = Bnm1 - t0*(SLC_TYPE(1.0)+t2*x)*x + t0*t1*(c/(c+SLC_TYPE(1.0)))*x*x;
    for (int n = 3; n < 10000; n++) {
        slc_type nf    = SLC_TYPE(n);
        slc_type nm1   = nf - SLC_TYPE(1.0);
        slc_type nm2   = nf - SLC_TYPE(2.0);
        slc_type npcm1 = nm1 + c;
        slc_type npcm2 = nm2 + c;
        slc_type tnm1  = SLC_TYPE(2.0)*nf - SLC_TYPE(1.0);
        slc_type tnm3  = SLC_TYPE(2.0)*nf - SLC_TYPE(3.0);
        slc_type tnm5  = SLC_TYPE(2.0)*nf - SLC_TYPE(5.0);
        slc_type n2    = nf*nf;
        slc_type npam1_npbm1 = atimesb + nm1*apb + nm1*nm1; /* |(n-1)+a|² */
        slc_type npam2_npbm2 = atimesb + nm2*apb + nm2*nm2; /* |(n-2)+a|² */
        slc_type F1 = (SLC_TYPE(3.0)*n2 + (apb-SLC_TYPE(6.0))*nf + SLC_TYPE(2.0)-atimesb-SLC_TYPE(2.0)*apb) / (SLC_TYPE(2.0)*tnm3*npcm1);
        slc_type F2 = -(SLC_TYPE(3.0)*n2-(apb+SLC_TYPE(6.0))*nf+SLC_TYPE(2.0)-atimesb)*npam1_npbm1 / (SLC_TYPE(4.0)*tnm1*tnm3*npcm2*npcm1);
        slc_type F3 = npam2_npbm2*npam1_npbm1*(nm2*nm2-nm2*apb+atimesb) / (SLC_TYPE(8.0)*tnm3*tnm3*tnm5*(nf+c-SLC_TYPE(3.0))*npcm2*npcm1);
        slc_type E  = -npam1_npbm1*(nf-c-SLC_TYPE(1.0)) / (SLC_TYPE(2.0)*tnm3*npcm2*npcm1);
        slc_type An = (SLC_TYPE(1.0)+F1*x)*Anm1 + (E+F2*x)*x*Anm2 + F3*x3*Anm3;
        slc_type Bn = (SLC_TYPE(1.0)+F1*x)*Bnm1 + (E+F2*x)*x*Bnm2 + F3*x3*Bnm3;
        slc_type r  = An/Bn;
        prec = FABS(F - r)/FABS(F);
        F = r;
        if (prec < SLC_TYPE(SLC_EPSILON)) break;
        if (FABS(An) > RECUR_BIG || FABS(Bn) > RECUR_BIG) {
            An/=RECUR_BIG; Bn/=RECUR_BIG; Anm1/=RECUR_BIG; Bnm1/=RECUR_BIG;
            Anm2/=RECUR_BIG; Bnm2/=RECUR_BIG; Anm3/=RECUR_BIG; Bnm3/=RECUR_BIG;
        } else if (FABS(An) < SLC_TYPE(1.0)/RECUR_BIG || FABS(Bn) < SLC_TYPE(1.0)/RECUR_BIG) {
            An*=RECUR_BIG; Bn*=RECUR_BIG; Anm1*=RECUR_BIG; Bnm1*=RECUR_BIG;
            Anm2*=RECUR_BIG; Bnm2*=RECUR_BIG; Anm3*=RECUR_BIG; Bnm3*=RECUR_BIG;
        }
        Bnm3=Bnm2; Bnm2=Bnm1; Bnm1=Bn;
        Anm3=Anm2; Anm2=Anm1; Anm1=An;
    }
    slc_type val = F;
    slc_type err = compute_err
        ? SLC_TYPE(2.0)*prec*FABS(F)
          + SLC_TYPE(8.0)*(FABS(aR)+FABS(aI)+SLC_TYPE(1.0))*SLC_TYPE(SLC_EPSILON)*FABS(F)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_2F1_conj_r -- ₂F₁(aR+iaI, aR−iaI; c; x)
 *
 * GSL reference: gsl/specfunc/hyperg_2F1.c : gsl_sf_hyperg_2F1_conj_e
 *
 * Parameters are a complex conjugate pair so the result is always real.
 * Series term: |(aR+k)+i·aI|² = (aR+k)²+aI²; no complex arithmetic needed.
 * No reflection formula is required: the series/Luke cover the full domain.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_2F1_conj_r(bool compute_err, slc_type aR, slc_type aI, slc_type c, slc_type x)
{
    const slc_type EPS = SLC_TYPE(1000.0) * SLC_TYPE(SLC_EPSILON);
    slc_type rintc    = floor(c + SLC_TYPE(0.5));
    bool c_neg_int    = c < SLC_TYPE(0.0) && FABS(c - rintc) < EPS;

    if (FABS(x) >= SLC_TYPE(1.0) || c_neg_int || c == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    if (   (FABS(x) < SLC_TYPE(0.25) && FABS(aR) < SLC_TYPE(20.0) && FABS(aI) < SLC_TYPE(20.0))
        || (c > SLC_TYPE(0.0) && x > SLC_TYPE(0.0)))
        return slc_hyperg_2f1_conj_series(compute_err, aR, aI, c, x);
    if (FABS(aR) < SLC_TYPE(10.0) && FABS(aI) < SLC_TYPE(10.0)) {
        if (x < SLC_TYPE(-0.25))
            return slc_hyperg_2f1_conj_luke(compute_err, aR, aI, c, x);
        else
            return slc_hyperg_2f1_conj_series(compute_err, aR, aI, c, x);
    }
    if (x < SLC_TYPE(0.0))
        return slc_hyperg_2f1_conj_luke(compute_err, aR, aI, c, x);
    return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0)); /* give up */
}
DEVICE_FUNC slc_type slc_sf_hyperg_2F1_conj(slc_type aR, slc_type aI, slc_type c, slc_type x) { return slc_sf_hyperg_2F1_conj_r(false, aR, aI, c, x).x; }

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_2F1_renorm_r -- ₂F₁(a,b;c;x) / Γ(c)
 *
 * GSL reference: gsl/specfunc/hyperg_2F1.c : gsl_sf_hyperg_2F1_renorm_e
 *
 * c generic: val = 2F1(a,b;c;x) · exp(−lnΓ(c)) · sgn(Γ(c))
 *
 * c negative integer: 2F1(a,b;c;x) has a pole in 1/Γ(c), so the
 * regularized value needs careful treatment (A+S 15.1.2):
 *   • If a or b is a negative integer with |a| or |b| < |c| the series
 *     terminates before the pole ⟹ result = 0.
 *   • Otherwise:
 *       2F1/Γ(c) = Γ(a−c+1)Γ(b−c+1) / (Γ(a)Γ(b)Γ(2−c))
 *                  · 2F1(a−c+1, b−c+1; 2−c; x)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_2F1_renorm_r(bool compute_err, slc_type a, slc_type b, slc_type c, slc_type x)
{
    const slc_type EPS = SLC_TYPE(1000.0) * SLC_TYPE(SLC_EPSILON);
    slc_type rinta = floor(a + SLC_TYPE(0.5));
    slc_type rintb = floor(b + SLC_TYPE(0.5));
    slc_type rintc = floor(c + SLC_TYPE(0.5));
    bool a_neg_int = a < SLC_TYPE(0.0) && FABS(a - rinta) < EPS;
    bool b_neg_int = b < SLC_TYPE(0.0) && FABS(b - rintb) < EPS;
    bool c_neg_int = c < SLC_TYPE(0.0) && FABS(c - rintc) < EPS;

    if (c_neg_int) {
        if ((a_neg_int && a > c + SLC_TYPE(0.1)) || (b_neg_int && b > c + SLC_TYPE(0.1))) {
            /* series terminates before the pole in Γ(c): 2F1/Γ(c) = 0 */
            return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
        }
        /* A+S 15.1.2 transformation to avoid the pole */
        slc_vec2_type sg1 = slc_sf_lngamma_sgn(a - c + SLC_TYPE(1.0));
        slc_vec2_type sg2 = slc_sf_lngamma_sgn(b - c + SLC_TYPE(1.0));
        slc_vec2_type sg3 = slc_sf_lngamma_sgn(a);
        slc_vec2_type sg4 = slc_sf_lngamma_sgn(b);
        slc_vec2_type sg5 = slc_sf_lngamma_sgn(-c + SLC_TYPE(2.0));
        slc_type ln_pre = sg1.x + sg2.x - sg3.x - sg4.x - sg5.x;
        if (ln_pre > log(SLC_TYPE(SLC_MAX)))
            return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
        slc_type sgn = sg1.y * sg2.y * sg3.y * sg4.y * sg5.y;
        slc_result F = slc_sf_hyperg_2F1_r(compute_err, a-c+SLC_TYPE(1.0), b-c+SLC_TYPE(1.0), -c+SLC_TYPE(2.0), x);
        slc_type pre = sgn * exp(ln_pre);
        slc_type val = pre * F.x;
        slc_type err = compute_err
            ? FABS(pre)*F.y + SLC_TYPE(4.0)*SLC_TYPE(SLC_EPSILON)*FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* generic c: divide by Γ(c) in log space */
    slc_vec2_type sg_c = slc_sf_lngamma_sgn(c);
    slc_result F = slc_sf_hyperg_2F1_r(compute_err, a, b, c, x);
    slc_type pre = sg_c.y * exp(-sg_c.x);
    slc_type val = pre * F.x;
    slc_type err = compute_err
        ? FABS(pre)*F.y + SLC_TYPE(4.0)*SLC_TYPE(SLC_EPSILON)*FABS(val)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_hyperg_2F1_renorm(slc_type a, slc_type b, slc_type c, slc_type x) { return slc_sf_hyperg_2F1_renorm_r(false, a, b, c, x).x; }

/* -------------------------------------------------------------------------
 * slc_sf_hyperg_2F1_conj_renorm_r -- ₂F₁(aR+iaI, aR−iaI; c; x) / Γ(c)
 *
 * GSL reference: gsl/specfunc/hyperg_2F1.c : gsl_sf_hyperg_2F1_conj_renorm_e
 *
 * c generic: val = 2F1_conj · exp(−lnΓ(c)) · sgn(Γ(c))
 *
 * c negative integer: same A+S 15.1.2 transformation as the real renorm,
 * but Γ(a−c+1) and Γ(a) are complex (a = aR+i·aI):
 *   prefactor = |Γ(aR−c+1+i·aI)|² / (|Γ(aR+i·aI)|² · Γ(2−c))
 *   ln_pre = 2·(ln|Γ(a−c+1)| − ln|Γ(a)|) − ln|Γ(2−c)|
 *   (phase cancels in |·|², so result remains positive real)
 *
 * a is a "negative integer" for the conjugate pair only when aI = 0 and
 * aR < 0 is an integer (otherwise the conjugate b = aR−i·aI is not).
 *
 * Dependencies:
 *   - slc_sf_hyperg_2F1_conj_r  — numerator
 *   - slc_sf_lngamma_sgn        — real Γ factors
 *   - slc_sf_lngamma_complex    — ln|Γ(aR+i·aI)| (stub until ported)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_hyperg_2F1_conj_renorm_r(bool compute_err, slc_type aR, slc_type aI, slc_type c, slc_type x)
{
    const slc_type EPS = SLC_TYPE(1000.0) * SLC_TYPE(SLC_EPSILON);
    slc_type rinta = floor(aR + SLC_TYPE(0.5));
    slc_type rintc = floor(c  + SLC_TYPE(0.5));
    bool a_neg_int = aR < SLC_TYPE(0.0) && FABS(aR - rinta) < EPS && aI == SLC_TYPE(0.0);
    bool c_neg_int = c  < SLC_TYPE(0.0) && FABS(c  - rintc) < EPS;

    if (c_neg_int) {
        if (a_neg_int && aR > c + SLC_TYPE(0.1)) {
            /* series terminates before the pole in Γ(c): result is 0 */
            return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
        }
        /* A+S 15.1.2: prefactor = |Γ(a-c+1)|² / (|Γ(a)|² · Γ(2-c))
         * ln_pre = 2·(ln|Γ(a-c+1)| - ln|Γ(a)|) - ln|Γ(2-c)|
         * Phase of complex gammas cancels; result is always positive. */
        slc_vec2_type g1 = slc_sf_lngamma_complex(aR - c + SLC_TYPE(1.0), aI); /* ln|Γ(a-c+1)| */
        slc_vec2_type g2 = slc_sf_lngamma_complex(aR,                      aI); /* ln|Γ(a)|     */
        slc_type      g3 = slc_sf_lngamma(false, -c + SLC_TYPE(2.0));           /* ln|Γ(2-c)|   */
        slc_type ln_pre = SLC_TYPE(2.0)*(g1.x - g2.x) - g3;
        if (ln_pre > log(SLC_TYPE(SLC_MAX)))
            return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
        slc_result F = slc_sf_hyperg_2F1_conj_r(compute_err, aR-c+SLC_TYPE(1.0), aI, -c+SLC_TYPE(2.0), x);
        slc_type pre = exp(ln_pre);  /* always positive: no sign factor */
        slc_type val = pre * F.x;
        slc_type err = compute_err
            ? FABS(pre)*F.y + SLC_TYPE(4.0)*SLC_TYPE(SLC_EPSILON)*FABS(val)
            : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* generic c: divide by Γ(c) in log space */
    slc_vec2_type sg_c = slc_sf_lngamma_sgn(c);
    slc_result F = slc_sf_hyperg_2F1_conj_r(compute_err, aR, aI, c, x);
    slc_type pre = sg_c.y * exp(-sg_c.x);
    slc_type val = pre * F.x;
    slc_type err = compute_err
        ? FABS(pre)*F.y + SLC_TYPE(4.0)*SLC_TYPE(SLC_EPSILON)*FABS(val)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_hyperg_2F1_conj_renorm(slc_type aR, slc_type aI, slc_type c, slc_type x) { return slc_sf_hyperg_2F1_conj_renorm_r(false, aR, aI, c, x).x; }

#endif /* _SLC_HYPERG_INC_ */
