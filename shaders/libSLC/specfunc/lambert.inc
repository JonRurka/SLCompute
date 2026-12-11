#ifndef _SLC_SPECFUNC_LAMBERT_INC_
#define _SLC_SPECFUNC_LAMBERT_INC_

/* -------------------------------------------------------------------------
 * slc_lambert_series_eval -- GSL port (lambert.c : series_eval)
 *
 * 12-term Horner in r near the branch point q = x + 1/e ≈ 0.
 * Called with r = sqrt(q) for W0, r = -sqrt(q) for Wm1.
 * Returns slc_type only; caller sets error estimate directly.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_type slc_lambert_series_eval(slc_type r)
{
    slc_type t_8 = SLC_TYPE(-8.401032217523977370984161688514)
                 + r*(SLC_TYPE( 12.250753501314460424)
                 + r*(SLC_TYPE(-18.100697012472442755)
                 + r* SLC_TYPE( 27.029044799010561650)));
    slc_type t_5 = SLC_TYPE( 3.066858901050631912893148922704)
                 + r*(SLC_TYPE(-4.175335600258177138854984177460)
                 + r*(SLC_TYPE( 5.858023729874774148815053846119)
                 + r* t_8));
    slc_type t_1 = SLC_TYPE( 2.331643981597124203363536062168)
                 + r*(SLC_TYPE(-1.812187885639363490240191647568)
                 + r*(SLC_TYPE( 1.936631114492359755363277457668)
                 + r*(SLC_TYPE(-2.353551201881614516821543561516)
                 + r* t_5)));
    return SLC_TYPE(-1.0) + r * t_1;
}

/* -------------------------------------------------------------------------
 * slc_lambert_halley_iteration -- GSL port (lambert.c : halley_iteration)
 *
 * Refines initial approximation w_initial to W(x) using Halley/Newton steps.
 * Uses Newton (w > 0) or Halley (w ≤ 0) per step, up to max_iters iterations.
 * tol = 10·ε·max(|w|, 1/(|w+1|·e))
 * Returns SLC_RESULT(.x = w, .y = 2·tol on convergence, |w| on max-iter).
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_lambert_halley_iteration(slc_type x, slc_type w_initial, int max_iters, bool compute_err)
{
    slc_type w         = w_initial;
    bool     converged = false;
    slc_type final_tol = SLC_TYPE(0.0);

    for (int i = 0; i < max_iters; i++) {
        slc_type e = exp(w);
        slc_type p = w + SLC_TYPE(1.0);
        slc_type t = w * e - x;

        if (w > SLC_TYPE(0.0)) {
            t = (t / p) / e;                                       /* Newton */
        } else {
            t /= e * p - SLC_TYPE(0.5) * (p + SLC_TYPE(1.0)) * t / p; /* Halley */
        }

        w -= t;

        slc_type tol = SLC_TYPE(10.0) * SLC_TYPE(SLC_DBL_EPSILON)
                     * max(FABS(w), SLC_TYPE(1.0) / (FABS(p) * e));

        if (FABS(t) < tol) {
            converged  = true;
            final_tol  = tol;
            break;
        }
    }

    slc_type err = converged
        ? (compute_err ? SLC_TYPE(2.0) * final_tol : SLC_TYPE(0.0))
        : (compute_err ? FABS(w)                   : SLC_TYPE(0.0));
    return SLC_RESULT(w, err);
}

DEVICE_FUNC slc_result slc_sf_lambert_W0_r(bool compute_err, slc_type x)
{
    slc_type one_over_E = SLC_TYPE(1.0) / SLC_TYPE(M_E);
    slc_type q          = x + one_over_E;

    if (x == SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    } else if (q < SLC_TYPE(0.0)) {
        /* x < -1/e: domain error; return branch-point value with sqrt(-q) error */
        slc_type err = compute_err ? sqrt(-q) : SLC_TYPE(0.0);
        return SLC_RESULT(SLC_TYPE(-1.0), err);
    } else if (q == SLC_TYPE(0.0)) {
        slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) : SLC_TYPE(0.0);
        return SLC_RESULT(SLC_TYPE(-1.0), err);
    } else if (q < SLC_TYPE(1.0e-03)) {
        /* series near branch point -1/e in sqrt(q) */
        slc_type r   = sqrt(q);
        slc_type val = slc_lambert_series_eval(r);
        slc_type err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    } else {
        slc_type w;
        if (x < SLC_TYPE(1.0)) {
            slc_type p = sqrt(SLC_TYPE(2.0) * SLC_TYPE(M_E) * q);
            w = SLC_TYPE(-1.0) + p * (SLC_TYPE(1.0) + p * (SLC_TYPE(-1.0/3.0) + p * SLC_TYPE(11.0/72.0)));
        } else {
            w = log(x);
            if (x > SLC_TYPE(3.0)) w -= log(w);
        }
        return slc_lambert_halley_iteration(x, w, 10, compute_err);
    }
}
DEVICE_FUNC slc_type slc_sf_lambert_W0(slc_type x) { return slc_sf_lambert_W0_r(false, x).x; }

DEVICE_FUNC slc_result slc_sf_lambert_Wm1_r(bool compute_err, slc_type x)
{
    if (x > SLC_TYPE(0.0)) {
        return slc_sf_lambert_W0_r(compute_err, x);
    } else if (x == SLC_TYPE(0.0)) {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    } else {
        slc_type one_over_E = SLC_TYPE(1.0) / SLC_TYPE(M_E);
        slc_type q          = x + one_over_E;

        if (q < SLC_TYPE(0.0)) {
            slc_type err = compute_err ? sqrt(-q) : SLC_TYPE(0.0);
            return SLC_RESULT(SLC_TYPE(-1.0), err);
        }

        slc_type w;
        if (x < SLC_TYPE(-1.0e-6)) {
            slc_type r = -sqrt(q);
            w = slc_lambert_series_eval(r);
            if (q < SLC_TYPE(3.0e-3)) {
                /* series alone is accurate enough; skip Halley */
                slc_type err = compute_err ? SLC_TYPE(5.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(w) : SLC_TYPE(0.0);
                return SLC_RESULT(w, err);
            }
        } else {
            /* asymptotic near x = 0⁻: w ≈ L₁ − L₂ + L₂/L₁ */
            slc_type L_1 = log(-x);
            slc_type L_2 = log(-L_1);
            w = L_1 - L_2 + L_2 / L_1;
        }

        return slc_lambert_halley_iteration(x, w, 32, compute_err);
    }
}
DEVICE_FUNC slc_type slc_sf_lambert_Wm1(slc_type x) { return slc_sf_lambert_Wm1_r(false, x).x; }

#endif
