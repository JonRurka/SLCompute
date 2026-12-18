#ifndef _SLC_SPECFUNC_MATHIEU_INC_
#define _SLC_SPECFUNC_MATHIEU_INC_

#ifndef SLC_SF_MATHIEU_A_USE_GPU_IMPL
#define SLC_SF_MATHIEU_A_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_MATHIEU_B_USE_GPU_IMPL
#define SLC_SF_MATHIEU_B_USE_GPU_IMPL false
#endif

/* -------------------------------------------------------------------------
 * ceer -- GSL port (mathieu_charv.c : ceer)
 *
 * Even continued-fraction residual for the a_n characteristic value when
 * order is even: f(aa) = term_down + term_up - aa, root sought at f=0.
 * Upward tail: nterms Steed steps from the top; downward: order/2-1 steps.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_ceer(int order, slc_type qq, slc_type aa, int nterms)
{
    slc_type term;

    if (order == 0)
        term = SLC_TYPE(0.0);
    else
    {
        term = SLC_TYPE(2.0) * qq * qq / aa;

        if (order != 2)
        {
            int n1 = order / 2 - 1;
            for (int ii = 0; ii < n1; ii++)
            {
                slc_type d = SLC_TYPE(ii + 1);
                term = qq * qq / (aa - SLC_TYPE(4.0) * d * d - term);
            }
        }
    }

    term += SLC_TYPE(order * order);

    slc_type term1 = SLC_TYPE(0.0);
    for (int ii = 0; ii < nterms; ii++)
    {
        slc_type k = SLC_TYPE(order + 2 * (nterms - ii));
        term1 = qq * qq / (aa - k * k - term1);
    }

    if (order == 0)
        term1 *= SLC_TYPE(2.0);

    return term + term1 - aa;
}

/* -------------------------------------------------------------------------
 * ceor -- GSL port (mathieu_charv.c : ceor)
 *
 * Odd continued-fraction residual for the a_n characteristic value when
 * order is odd: initial term = q, downward tail has (order/2 - 0.5) steps.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_ceor(int order, slc_type qq, slc_type aa, int nterms)
{
    slc_type term = qq;
    int n1 = (order - 1) / 2; /* GSL: (int)((float)order/2.0 - 0.5); equiv for odd order */

    for (int ii = 0; ii < n1; ii++)
    {
        slc_type k = SLC_TYPE(2 * ii + 1);
        term = qq * qq / (aa - k * k - term);
    }

    term += SLC_TYPE(order * order);

    slc_type term1 = SLC_TYPE(0.0);
    for (int ii = 0; ii < nterms; ii++)
    {
        slc_type k = SLC_TYPE(order + 2 * (nterms - ii));
        term1 = qq * qq / (aa - k * k - term1);
    }

    return term + term1 - aa;
}

/* -------------------------------------------------------------------------
 * seer -- GSL port (mathieu_charv.c : seer)
 *
 * Even continued-fraction residual for the b_n characteristic value when
 * order is even: initial term = 0, downward tail has order/2-1 steps.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_seer(int order, slc_type qq, slc_type aa, int nterms)
{
    slc_type term = SLC_TYPE(0.0);
    int n1 = order / 2 - 1;

    for (int ii = 0; ii < n1; ii++)
    {
        slc_type d = SLC_TYPE(ii + 1);
        term = qq * qq / (aa - SLC_TYPE(4.0) * d * d - term);
    }

    term += SLC_TYPE(order * order);

    slc_type term1 = SLC_TYPE(0.0);
    for (int ii = 0; ii < nterms; ii++)
    {
        slc_type k = SLC_TYPE(order + 2 * (nterms - ii));
        term1 = qq * qq / (aa - k * k - term1);
    }

    return term + term1 - aa;
}

/* -------------------------------------------------------------------------
 * seor -- GSL port (mathieu_charv.c : seor)
 *
 * Odd continued-fraction residual for the b_n characteristic value when
 * order is odd: initial term = -q, downward tail has (order/2 - 0.5) steps.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_seor(int order, slc_type qq, slc_type aa, int nterms)
{
    slc_type term = -qq;
    int n1 = (order - 1) / 2; /* GSL: (int)((float)order/2.0 - 0.5); equiv for odd order */

    for (int ii = 0; ii < n1; ii++)
    {
        slc_type k = SLC_TYPE(2 * ii + 1);
        term = qq * qq / (aa - k * k - term);
    }

    term += SLC_TYPE(order * order);

    slc_type term1 = SLC_TYPE(0.0);
    for (int ii = 0; ii < nterms; ii++)
    {
        slc_type k = SLC_TYPE(order + 2 * (nterms - ii));
        term1 = qq * qq / (aa - k * k - term1);
    }

    return term + term1 - aa;
}

/* -------------------------------------------------------------------------
 * slc_mathieu_asymptotic -- GSL port (mathieu_charv.c : asymptotic)
 *
 * 6th-order asymptotic expansion for the characteristic value at large q.
 * Alhargan (2000) Eq. 38, p. 397; uses only sqrt.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_asymptotic(int order, slc_type qq)
{
    slc_type nn = SLC_TYPE(2 * order + 1);
    slc_type n2 = nn * nn;
    slc_type n4 = n2 * n2;
    slc_type n6 = n4 * n2;

    slc_type hh  = SLC_TYPE(2.0) * sqrt(qq);
    slc_type ah  = SLC_TYPE(16.0) * hh;
    slc_type ah2 = ah * ah;
    slc_type ah3 = ah2 * ah;
    slc_type ah4 = ah3 * ah;
    slc_type ah5 = ah4 * ah;

    /* Alhargan (2000) Eq. 38, p. 397 */
    slc_type asymp  = -SLC_TYPE(2.0)*qq + nn*hh - SLC_TYPE(0.125)*(n2 + SLC_TYPE(1.0));
    asymp -= SLC_TYPE(0.25)*nn*(                                        n2 +     SLC_TYPE(3.0)) / ah;
    asymp -= SLC_TYPE(0.25)*   (SLC_TYPE(  5.0)*n4 + SLC_TYPE(   34.0)*n2 +     SLC_TYPE(9.0)) / ah2;
    asymp -= SLC_TYPE(0.25)*nn*(SLC_TYPE( 33.0)*n4 + SLC_TYPE(  410.0)*n2 + SLC_TYPE(  405.0)) / ah3;
    asymp -=                   (SLC_TYPE( 63.0)*n6 + SLC_TYPE( 1260.0)*n4 + SLC_TYPE( 2943.0)*n2 + SLC_TYPE(  486.0)) / ah4;
    asymp -=                nn*(SLC_TYPE(527.0)*n6 + SLC_TYPE(15617.0)*n4 + SLC_TYPE(69001.0)*n2 + SLC_TYPE(41607.0)) / ah5;

    return asymp;
}

/* -------------------------------------------------------------------------
 * slc_mathieu_solve_cubic -- GSL port (mathieu_charv.c : solve_cubic)
 *
 * Real root of x³ + c2·x² + c1·x + c0 = 0 via Cardano / trigonometric
 * method. Uses sqrt, pow (cube root), acos, cos, FABS.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_solve_cubic(slc_type c2, slc_type c1, slc_type c0)
{
    slc_type qq = (SLC_TYPE(3.0)*c1 - c2*c2) / SLC_TYPE(9.0);
    slc_type rr = (SLC_TYPE(9.0)*c2*c1 - SLC_TYPE(27.0)*c0 - SLC_TYPE(2.0)*c2*c2*c2) / SLC_TYPE(54.0);
    slc_type ww = qq*qq*qq + rr*rr;

    slc_type ss, tt;

    if (ww >= SLC_TYPE(0.0))
    {
        slc_type t1 = rr + sqrt(ww);
        ss = FABS(t1)/t1 * pow(FABS(t1), SLC_TYPE(1.0/3.0));
        t1 = rr - sqrt(ww);
        tt = FABS(t1)/t1 * pow(FABS(t1), SLC_TYPE(1.0/3.0));
    }
    else
    {
        slc_type theta = acos(rr / sqrt(-qq*qq*qq));
        ss = SLC_TYPE(2.0)*sqrt(-qq) * cos((theta + SLC_TYPE(4.0)*SLC_TYPE(M_PI)) / SLC_TYPE(3.0));
        tt = SLC_TYPE(0.0);
    }

    return ss + tt - c2/SLC_TYPE(3.0);
}

/* -------------------------------------------------------------------------
 * slc_mathieu_approx_c -- GSL port (mathieu_charv.c : approx_c)
 *
 * Initial approximation for the even characteristic value a_n(q).
 * Orders 0-3: closed-form formulas (Alhargan Eqs. 31-34) or cubic.
 * Orders 4-69: Eq. 30 perturbation series, blended with asymptotic.
 * Orders ≥70: n².
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_approx_c(int order, slc_type qq)
{
    if (order < 0)
        return SLC_TYPE(SLC_NAN); /* GSL: GSL_ERROR_VAL(GSL_EINVAL, 0.0) */

    slc_type c0 = SLC_TYPE(0.0), c1 = SLC_TYPE(0.0), c2 = SLC_TYPE(0.0);

    switch (order)
    {
        case 0:
            if (qq <= SLC_TYPE(4.0))
                return SLC_TYPE(2.0) - sqrt(SLC_TYPE(4.0) + SLC_TYPE(2.0)*qq*qq); /* Alhargan Eq. 31 */
            else
                return slc_mathieu_asymptotic(order, qq);

        case 1:
            if (qq <= SLC_TYPE(4.0))
                return SLC_TYPE(5.0) + SLC_TYPE(0.5)*(qq - sqrt(SLC_TYPE(5.0)*qq*qq - SLC_TYPE(16.0)*qq + SLC_TYPE(64.0))); /* Alhargan Eq. 32 */
            else
                return slc_mathieu_asymptotic(order, qq);

        case 2:
            if (qq <= SLC_TYPE(3.0))
            {
                c2 = SLC_TYPE(-8.0);                              /* Alhargan Eq. 33 */
                c1 = SLC_TYPE(-48.0) - SLC_TYPE(3.0)*qq*qq;
                c0 = SLC_TYPE(20.0)*qq*qq;
            }
            else
                return slc_mathieu_asymptotic(order, qq);
            break;

        case 3:
            if (qq <= SLC_TYPE(6.25))
            {
                c2 = -qq - SLC_TYPE(8.0);                        /* Alhargan Eq. 34 */
                c1 = SLC_TYPE(16.0)*qq - SLC_TYPE(128.0) - SLC_TYPE(2.0)*qq*qq;
                c0 = qq*qq*(qq + SLC_TYPE(8.0));
            }
            else
                return slc_mathieu_asymptotic(order, qq);
            break;

        default:
            if (order < 70)
            {
                slc_type n2  = SLC_TYPE(order * order);
                slc_type n22 = (n2 - SLC_TYPE(1.0)) * (n2 - SLC_TYPE(1.0));
                slc_type q2  = qq * qq;
                slc_type q4  = q2 * q2;

                slc_type approx = n2 + SLC_TYPE(0.5)*q2 / (n2 - SLC_TYPE(1.0)); /* Alhargan Eq. 30 */
                approx += (SLC_TYPE(5.0)*n2 + SLC_TYPE(7.0)) * q4 /
                          (SLC_TYPE(32.0)*n22*(n2 - SLC_TYPE(1.0))*(n2 - SLC_TYPE(4.0)));
                approx += (SLC_TYPE(9.0)*n2*n2 + SLC_TYPE(58.0)*n2 + SLC_TYPE(29.0)) * q4*q2 /
                          (SLC_TYPE(64.0)*n22*n22*(n2 - SLC_TYPE(1.0))*(n2 - SLC_TYPE(4.0))*(n2 - SLC_TYPE(9.0)));

                if (SLC_TYPE(1.4)*SLC_TYPE(order) < SLC_TYPE(2.0)*sqrt(qq))
                {   /* transition zone: blend perturbation series with asymptotic */
                    approx += slc_mathieu_asymptotic(order, qq);
                    approx *= SLC_TYPE(0.5);
                }

                return approx;
            }
            else
                return SLC_TYPE(order * order);
    }

    /* Reached only from cases 2 and 3 when qq is in the low range */
    slc_type approx = slc_mathieu_solve_cubic(c2, c1, c0);

    if (approx < SLC_TYPE(0.0) && sqrt(qq) > SLC_TYPE(0.1)*SLC_TYPE(order))
        return slc_mathieu_asymptotic(order - 1, qq);
    else
        return SLC_TYPE(order * order) + FABS(approx);
}

/* -------------------------------------------------------------------------
 * slc_mathieu_approx_s -- GSL port (mathieu_charv.c : approx_s)
 *
 * Initial approximation for the odd characteristic value b_n(q).
 * Orders 1-3: closed-form formulas (Alhargan Eqs. 35-37) or cubic.
 * Orders 4-69: Eq. 30 perturbation series, blended with asymptotic.
 * Orders ≥70: n².
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_mathieu_approx_s(int order, slc_type qq)
{
    if (order < 1)
        return SLC_TYPE(SLC_NAN); /* GSL: GSL_ERROR_VAL(GSL_EINVAL, 0.0); b_0 undefined */

    slc_type c0 = SLC_TYPE(0.0), c1 = SLC_TYPE(0.0), c2 = SLC_TYPE(0.0);

    switch (order)
    {
        case 1:
            if (qq <= SLC_TYPE(4.0))
                return SLC_TYPE(5.0) - SLC_TYPE(0.5)*(qq + sqrt(SLC_TYPE(5.0)*qq*qq + SLC_TYPE(16.0)*qq + SLC_TYPE(64.0))); /* Alhargan Eq. 35 */
            else
                return slc_mathieu_asymptotic(order - 1, qq);

        case 2:
            if (qq <= SLC_TYPE(5.0))
                return SLC_TYPE(10.0) - sqrt(SLC_TYPE(36.0) + qq*qq); /* Alhargan Eq. 36 */
            else
                return slc_mathieu_asymptotic(order - 1, qq);

        case 3:
            if (qq <= SLC_TYPE(6.25))
            {
                c2 = qq - SLC_TYPE(8.0);                              /* Alhargan Eq. 37 */
                c1 = SLC_TYPE(-128.0) - SLC_TYPE(16.0)*qq - SLC_TYPE(2.0)*qq*qq;
                c0 = qq*qq*(SLC_TYPE(8.0) - qq);
            }
            else
                return slc_mathieu_asymptotic(order - 1, qq);
            break;

        default:
            if (order < 70)
            {
                slc_type n2  = SLC_TYPE(order * order);
                slc_type n22 = (n2 - SLC_TYPE(1.0)) * (n2 - SLC_TYPE(1.0));
                slc_type q2  = qq * qq;
                slc_type q4  = q2 * q2;

                slc_type approx = n2 + SLC_TYPE(0.5)*q2 / (n2 - SLC_TYPE(1.0)); /* Alhargan Eq. 30 */
                approx += (SLC_TYPE(5.0)*n2 + SLC_TYPE(7.0)) * q4 /
                          (SLC_TYPE(32.0)*n22*(n2 - SLC_TYPE(1.0))*(n2 - SLC_TYPE(4.0)));
                approx += (SLC_TYPE(9.0)*n2*n2 + SLC_TYPE(58.0)*n2 + SLC_TYPE(29.0)) * q4*q2 /
                          (SLC_TYPE(64.0)*n22*n22*(n2 - SLC_TYPE(1.0))*(n2 - SLC_TYPE(4.0))*(n2 - SLC_TYPE(9.0)));

                if (SLC_TYPE(1.4)*SLC_TYPE(order) < SLC_TYPE(2.0)*sqrt(qq))
                {   /* transition zone: blend perturbation series with asymptotic */
                    approx += slc_mathieu_asymptotic(order - 1, qq);
                    approx *= SLC_TYPE(0.5);
                }

                return approx;
            }
            else
                return SLC_TYPE(order * order);
    }

    /* Reached only from case 3 when qq is in the low range */
    slc_type approx = slc_mathieu_solve_cubic(c2, c1, c0);

    if (approx < SLC_TYPE(0.0) && sqrt(qq) > SLC_TYPE(0.1)*SLC_TYPE(order))
        return slc_mathieu_asymptotic(order - 1, qq);
    else
        return SLC_TYPE(order * order) + FABS(approx);
}

/* -------------------------------------------------------------------------
 * slc_mathieu_charv_r -- shared driver for a_r and b_r
 *
 * Avoids mutual recursion (illegal in GLSL/HLSL/OpenCL) by normalising
 * the negative-q symmetry A&S 20.8.3 into input parameters before the
 * secant loop:
 *   even n: a_n(-q) = a_n(q),  b_n(-q) = b_n(q)   → flip sign of q only
 *   odd  n: a_n(-q) = b_n(q),  b_n(-q) = a_n(q)   → flip sign of q + swap type
 *
 * is_even_type=true  → computing a_n (uses ceer/ceor, approx_c)
 * is_even_type=false → computing b_n (uses seer/seor, approx_s)
 *
 * Outer retry loop bounded to 1000 iterations; inner secant loop bounded
 * to 41 iterations; CF tail bounded to 50 terms.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_mathieu_charv_r(bool compute_err, bool is_even_type,
                                           int order, slc_type q)
{
    /* Normalise inputs via A&S 20.8.3 symmetry — eliminates mutual recursion */
    int  n    = abs(order);
    bool type = is_even_type;
    if (q < SLC_TYPE(0.0))
    {
        q = -q;
        if (n % 2 != 0) type = !type;  /* odd n: a_n(-q)=b_n(q), b_n(-q)=a_n(q) */
    }

    if (!type && n == 0)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));  /* b_0 undefined */

    if (q == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(n * n), SLC_TYPE(0.0));  /* a_n(0) = b_n(0) = n² */

    int even_odd = (n % 2 != 0) ? 1 : 0;
    int nterms   = 50;

    slc_type aa_approx = type ? slc_mathieu_approx_c(n, q)
                              : slc_mathieu_approx_s(n, q);
    slc_type aa_orig   = aa_approx;
    slc_type aa        = aa_approx;

    slc_type err_val  = SLC_TYPE(SLC_EPSILON);
    int      dir      = 0;
    slc_type da       = SLC_TYPE(0.025);
    int      counter  = 0;
    bool     converged = false;

    for (int outer = 0; outer < 1000 && !converged; outer++)
    {
        slc_type a1  = aa + SLC_TYPE(0.001);
        slc_type fa1 = type ? (even_odd == 0 ? slc_mathieu_ceer(n, q, a1, nterms)
                                             : slc_mathieu_ceor(n, q, a1, nterms))
                            : (even_odd == 0 ? slc_mathieu_seer(n, q, a1, nterms)
                                             : slc_mathieu_seor(n, q, a1, nterms));
        bool inner_done = false;

        for (int ii = 0; ii <= 41 && !inner_done; ii++)
        {
            slc_type fa = type ? (even_odd == 0 ? slc_mathieu_ceer(n, q, aa, nterms)
                                                : slc_mathieu_ceor(n, q, aa, nterms))
                               : (even_odd == 0 ? slc_mathieu_seer(n, q, aa, nterms)
                                                : slc_mathieu_seor(n, q, aa, nterms));
            slc_type a2 = a1;
            a1 = aa;

            if (fa == fa1)
            {
                err_val    = SLC_TYPE(SLC_EPSILON);
                inner_done = true;
            }
            else
            {
                aa -= (aa - a2) / (fa - fa1) * fa;
                slc_type dela = FABS(aa - a2);

                if (dela < SLC_TYPE(SLC_EPSILON)) /* GSL b_e uses 1e-18; SLC_EPSILON is precision-appropriate */
                {
                    err_val    = SLC_TYPE(SLC_EPSILON);
                    inner_done = true;
                }
                else if (ii > 40)
                {
                    err_val    = dela;
                    inner_done = true;
                }
                else
                {
                    fa1 = fa;
                }
            }
        }

        slc_type divergence = FABS(aa - aa_orig);
        bool too_far = divergence > (SLC_TYPE(3.0) + SLC_TYPE(0.01)*SLC_TYPE(n)*FABS(aa_orig)) ||
                       (n > 10 && divergence > SLC_TYPE(1.5)*SLC_TYPE(n));

        if (too_far)
        {
            counter++;
            if (counter >= 1000)
            {
                err_val   = divergence;
                converged = true;
            }
            else
            {
                if (aa > aa_orig)
                {
                    if (dir == 1) da *= SLC_TYPE(0.5);
                    dir = -1;
                }
                else
                {
                    if (dir == -1) da *= SLC_TYPE(0.5);
                    dir = 1;
                }
                aa_approx += SLC_TYPE(dir) * da * SLC_TYPE(counter);
                aa = aa_approx;
            }
        }
        else
        {
            converged = true;
        }
    }

    return SLC_RESULT(aa, compute_err ? err_val : SLC_TYPE(0.0));
}

DEVICE_FUNC slc_result slc_sf_mathieu_a_r(bool compute_err, int order, slc_type q)
{
    return slc_mathieu_charv_r(compute_err, true, order, q);
}

DEVICE_FUNC slc_type slc_sf_mathieu_a(int order, slc_type q)
{
    return slc_sf_mathieu_a_r(false, order, q).x;
}

DEVICE_FUNC slc_result slc_sf_mathieu_b_r(bool compute_err, int order, slc_type q)
{
    return slc_mathieu_charv_r(compute_err, false, order, q);
}

DEVICE_FUNC slc_type slc_sf_mathieu_b(int order, slc_type q)
{
    return slc_sf_mathieu_b_r(false, order, q).x;
}

#endif
