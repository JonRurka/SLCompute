#ifndef _SLC_SPECFUNC_ELLINT_INC_
#define _SLC_SPECFUNC_ELLINT_INC_

/* Carlson iteration tolerance — replaces gsl_mode_t; SLC precision is compile-time */
#ifdef SLC_DOUBLE
#define SLC_ELLINT_ERRTOL SLC_TYPE(0.001)
#else
#define SLC_ELLINT_ERRTOL SLC_TYPE(0.03)
#endif

/* -------------------------------------------------------------------------
 * slc_sf_ellint_RF_r -- Carlson's RF(x,y,z) = ½∫₀^∞ dt/√((t+x)(t+y)(t+z))
 *
 * GSL reference: gsl/specfunc/ellint.c : gsl_sf_ellint_RF_e
 *
 * Preconditions: x,y,z ≥ 0; at most one zero; x+y, x+z, y+z > 5·SLC_MIN
 *                max(x,y,z) < 0.2·SLC_MAX
 *
 * Algorithm (Carlson Duplication, Numer. Math. 33 (1979) 1):
 *   lolim = 5·SLC_MIN
 *   uplim = 0.2·SLC_MAX
 *   domain  x<0 || y<0 || z<0 || x+y<lolim || x+z<lolim || y+z<lolim → NaN
 *   domain  max(x,y,z) >= uplim → NaN
 *   iterate until max(|xndev|,|yndev|,|zndev|) < errtol:
 *     mu     = (xn+yn+zn)/3
 *     xndev  = 2 − (mu+xn)/mu
 *     yndev  = 2 − (mu+yn)/mu
 *     zndev  = 2 − (mu+zn)/mu
 *     lamda  = √xn(√yn+√zn) + √yn√zn
 *     xn,yn,zn ← (xn+lamda)/4
 *   e2 = xndev·yndev − zndev²
 *   e3 = xndev·yndev·zndev
 *   s  = 1 + (e2/24 − 0.1 − 3e3/44)·e2 + e3/14
 *   val = s/√mu,  err = SLC_EPSILON·|val|   (prec = SLC_EPSILON)
 *   max iterations = 10000; on non-convergence → NaN   SLC diverges: GSL returns MAXITER error
 *
 * Dependencies: FABS, sqrt, SLC_TYPE, SLC_RESULT, SLC_EPSILON,
 *               SLC_MIN, SLC_MAX, SLC_ELLINT_ERRTOL, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_ellint_RF_r(bool compute_err, slc_type x, slc_type y, slc_type z)
{
    const slc_type lolim = SLC_TYPE(5.0) * SLC_TYPE(SLC_MIN);
    const slc_type uplim = SLC_TYPE(0.2) * SLC_TYPE(SLC_MAX);

    if (x < SLC_TYPE(0.0) || y < SLC_TYPE(0.0) || z < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    if (x+y < lolim || x+z < lolim || y+z < lolim)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    if (max(x, max(y, z)) >= uplim)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    const slc_type c1 = SLC_TYPE(1.0 / 24.0);
    const slc_type c2 = SLC_TYPE(3.0 / 44.0);
    const slc_type c3 = SLC_TYPE(1.0 / 14.0);

    slc_type xn = x, yn = y, zn = z;
    slc_type mu = SLC_TYPE(0.0), xndev = SLC_TYPE(0.0), yndev = SLC_TYPE(0.0), zndev = SLC_TYPE(0.0);
    bool converged = false;

    for (int n = 0; n < 10000; n++) {
        mu    = (xn + yn + zn) / SLC_TYPE(3.0);
        xndev = SLC_TYPE(2.0) - (mu + xn) / mu;
        yndev = SLC_TYPE(2.0) - (mu + yn) / mu;
        zndev = SLC_TYPE(2.0) - (mu + zn) / mu;
        if (max(FABS(xndev), max(FABS(yndev), FABS(zndev))) < SLC_ELLINT_ERRTOL) {
            converged = true;
            break;
        }
        slc_type xnroot = sqrt(xn);
        slc_type ynroot = sqrt(yn);
        slc_type znroot = sqrt(zn);
        slc_type lamda  = xnroot * (ynroot + znroot) + ynroot * znroot;
        xn = (xn + lamda) * SLC_TYPE(0.25);
        yn = (yn + lamda) * SLC_TYPE(0.25);
        zn = (zn + lamda) * SLC_TYPE(0.25);
    }

    if (!converged)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type e2  = xndev * yndev - zndev * zndev;
    slc_type e3  = xndev * yndev * zndev;
    slc_type s   = SLC_TYPE(1.0) + (c1*e2 - SLC_TYPE(0.1) - c2*e3)*e2 + c3*e3;
    slc_type val = s / sqrt(mu);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_ellint_RF(slc_type x, slc_type y, slc_type z)
{
    return slc_sf_ellint_RF_r(false, x, y, z).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_ellint_RD_r -- Carlson's RD(x,y,z) = 3/2∫₀^∞ dt/((t+x)^½(t+y)^½(t+z)^(3/2))
 *
 * GSL reference: gsl/specfunc/ellint.c : gsl_sf_ellint_RD_e
 *
 * Preconditions: min(x,y) ≥ 0; min(x+y,z) > 2/SLC_MAX^(2/3)
 *                max(x,y,z) < (0.1·errtol/SLC_MIN)^(2/3)
 *
 * Algorithm (Carlson Duplication, Numer. Math. 33 (1979) 1):
 *   domain/limit checks with lolim=2/SLC_MAX^(2/3), uplim=(0.1·errtol/SLC_MIN)^(2/3)
 *   iterate until max(|xndev|,|yndev|,|zndev|) < errtol:
 *     mu       = (xn+yn+3·zn)/5
 *     devs     = (mu−xn)/mu, (mu−yn)/mu, (mu−zn)/mu
 *     lamda    = √xn(√yn+√zn) + √yn√zn
 *     sigma   += power4 / (√zn·(zn+lamda))
 *     power4  *= 0.25;  xn,yn,zn ← (·+lamda)/4
 *   ea = xndev·yndev;  eb = zndev²;  ec = ea−eb;  ed = ea−6eb;  ef = ed+2ec
 *   s1 = ed·(−3/14 + ec·3/44·0.25·ed − ec·3/26·zndev·ef)   [c1..c4 from GSL]
 *   s2 = zndev·(ef/6 + zndev·(−ec·9/22 + zndev·3/26·ea))
 *   val = 3·sigma + power4·(1+s1+s2)/(mu·√mu)
 *   err = SLC_EPSILON·|val|
 *   max iterations = 10000; on non-convergence → NaN  SLC diverges: GSL returns MAXITER error
 *
 * Dependencies: FABS, sqrt, pow, SLC_TYPE, SLC_RESULT, SLC_EPSILON,
 *               SLC_MIN, SLC_MAX, SLC_ELLINT_ERRTOL, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_ellint_RD_r(bool compute_err, slc_type x, slc_type y, slc_type z)
{
    const slc_type lolim = SLC_TYPE(2.0) / pow(SLC_TYPE(SLC_MAX), SLC_TYPE(2.0/3.0));
    const slc_type uplim = pow(SLC_TYPE(0.1) * SLC_ELLINT_ERRTOL / SLC_TYPE(SLC_MIN),
                               SLC_TYPE(2.0/3.0));

    if (min(x, y) < SLC_TYPE(0.0) || min(x+y, z) < lolim)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    if (max(x, max(y, z)) >= uplim)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    const slc_type c1 = SLC_TYPE(3.0 / 14.0);
    const slc_type c2 = SLC_TYPE(1.0 /  6.0);
    const slc_type c3 = SLC_TYPE(9.0 / 22.0);
    const slc_type c4 = SLC_TYPE(3.0 / 26.0);

    slc_type xn = x, yn = y, zn = z;
    slc_type sigma  = SLC_TYPE(0.0);
    slc_type power4 = SLC_TYPE(1.0);
    slc_type mu = SLC_TYPE(0.0), xndev = SLC_TYPE(0.0), yndev = SLC_TYPE(0.0), zndev = SLC_TYPE(0.0);
    bool converged = false;

    for (int n = 0; n < 10000; n++) {
        mu    = (xn + yn + SLC_TYPE(3.0)*zn) * SLC_TYPE(0.2);
        xndev = (mu - xn) / mu;
        yndev = (mu - yn) / mu;
        zndev = (mu - zn) / mu;
        if (max(FABS(xndev), max(FABS(yndev), FABS(zndev))) < SLC_ELLINT_ERRTOL) {
            converged = true;
            break;
        }
        slc_type xnroot = sqrt(xn);
        slc_type ynroot = sqrt(yn);
        slc_type znroot = sqrt(zn);
        slc_type lamda  = xnroot * (ynroot + znroot) + ynroot * znroot;
        sigma  += power4 / (znroot * (zn + lamda));
        power4 *= SLC_TYPE(0.25);
        xn = (xn + lamda) * SLC_TYPE(0.25);
        yn = (yn + lamda) * SLC_TYPE(0.25);
        zn = (zn + lamda) * SLC_TYPE(0.25);
    }

    if (!converged)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type ea  = xndev * yndev;
    slc_type eb  = zndev * zndev;
    slc_type ec  = ea - eb;
    slc_type ed  = ea - SLC_TYPE(6.0)*eb;
    slc_type ef  = ed + ec + ec;
    slc_type s1  = ed * (-c1 + SLC_TYPE(0.25)*c3*ed - SLC_TYPE(1.5)*c4*zndev*ef);
    slc_type s2  = zndev * (c2*ef + zndev * (-c3*ec + zndev*c4*ea));
    slc_type val = SLC_TYPE(3.0)*sigma + power4*(SLC_TYPE(1.0) + s1 + s2) / (mu * sqrt(mu));
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_ellint_RD(slc_type x, slc_type y, slc_type z)
{
    return slc_sf_ellint_RD_r(false, x, y, z).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_ellint_Kcomp_r -- K(k) = ∫₀^(π/2) dθ/√(1−k²sin²θ) = RF(0, 1−k², 1)
 *
 * GSL reference: gsl/specfunc/ellint.c : gsl_sf_ellint_Kcomp_e   [Carlson (4.5)]
 *
 * Note: gsl_mode_t dropped; errtol/prec determined at compile time by SLC_DOUBLE.
 *
 * Branches:
 *   k² >= 1              → NaN (domain error)
 *   k² >= 1 − √ε        → A&S 17.3.34 near-singularity polynomial:
 *                          y  = 1 − k²
 *                          a  = {1.38629436112, 0.09666344259, 0.03590092383}
 *                          b  = {0.5, 0.12498593597, 0.06880248576}
 *                          ta = a[0] + y*(a[1] + y*a[2])
 *                          tb = −log(y) * (b[0] + y*(b[1] + y*b[2]))
 *                          val = ta + tb
 *                          err = 2ε(|val| + |k/y|)
 *   general              → RF = slc_sf_ellint_RF_r(0, 1−k², 1)
 *                          val = RF.x
 *                          err = RF.y + 0.5·ε/y   (cancellation correction near y=0)
 *
 * Dependencies: slc_sf_ellint_RF_r, log, FABS, SLC_TYPE, SLC_RESULT,
 *               SLC_EPSILON, SLC_SQRT_EPSILON, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_ellint_Kcomp_r(bool compute_err, slc_type k)
{
    slc_type k2 = k * k;

    if (k2 >= SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type y = SLC_TYPE(1.0) - k2;

    if (k2 >= SLC_TYPE(1.0) - SLC_TYPE(SLC_SQRT_EPSILON)) {
        /* A&S 17.3.34 — log-singular approximation near k=1 */
        const slc_type a0 = SLC_TYPE(1.38629436112);
        const slc_type a1 = SLC_TYPE(0.09666344259);
        const slc_type a2 = SLC_TYPE(0.03590092383);
        const slc_type b0 = SLC_TYPE(0.5);
        const slc_type b1 = SLC_TYPE(0.12498593597);
        const slc_type b2 = SLC_TYPE(0.06880248576);
        slc_type ta  = a0 + y*(a1 + y*a2);
        slc_type tb  = -log(y) * (b0 + y*(b1 + y*b2));
        slc_type val = ta + tb;
        slc_type err = compute_err
                     ? SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*(FABS(val) + FABS(k/y))
                     : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* General case: K(k) = RF(0, 1−k², 1) */
    slc_result rf = slc_sf_ellint_RF_r(compute_err, SLC_TYPE(0.0), y, SLC_TYPE(1.0));
    if (compute_err)
        rf.y += SLC_TYPE(0.5) * SLC_TYPE(SLC_EPSILON) / y;
    return rf;
}
DEVICE_FUNC slc_type slc_sf_ellint_Kcomp(slc_type k)
{
    return slc_sf_ellint_Kcomp_r(false, k).x;
}

/* -------------------------------------------------------------------------
 * slc_sf_ellint_Ecomp_r -- E(k) = ∫₀^(π/2) √(1−k²sin²θ) dθ
 *                               = RF(0,1−k²,1) − k²/3·RD(0,1−k²,1)
 *
 * GSL reference: gsl/specfunc/ellint.c : gsl_sf_ellint_Ecomp_e   [Carlson (4.6)]
 *
 * Note: gsl_mode_t dropped; errtol/prec determined at compile time by SLC_DOUBLE.
 *
 * Branches:
 *   k² >= 1              → NaN (domain error)
 *   k² >= 1 − √ε        → A&S 17.3.36 near-singularity polynomial:
 *                          y  = 1 − k²
 *                          a  = {0.44325141463, 0.06260601220, 0.04757383546}
 *                          b  = {0.24998368310, 0.09200180037, 0.04069697526}
 *                          ta = 1 + y*(a[0] + y*(a[1] + a[2]*y))
 *                          tb = −y*log(y) * (b[0] + y*(b[1] + b[2]*y))
 *                          val = ta + tb
 *                          err = 2ε|val|
 *   general              → RF = slc_sf_ellint_RF_r(0, 1−k², 1)
 *                          RD = slc_sf_ellint_RD_r(0, 1−k², 1)
 *                          val = RF.x − k²/3·RD.x
 *                          err = RF.y + k²/3·RD.y
 *
 * Dependencies: slc_sf_ellint_RF_r, slc_sf_ellint_RD_r, log,
 *               FABS, SLC_TYPE, SLC_RESULT, SLC_EPSILON, SLC_SQRT_EPSILON, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_ellint_Ecomp_r(bool compute_err, slc_type k)
{
    slc_type k2 = k * k;

    if (k2 >= SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type y = SLC_TYPE(1.0) - k2;

    if (k2 >= SLC_TYPE(1.0) - SLC_TYPE(SLC_SQRT_EPSILON)) {
        /* A&S 17.3.36 — log-singular approximation near k=1 */
        const slc_type a0 = SLC_TYPE(0.44325141463);
        const slc_type a1 = SLC_TYPE(0.06260601220);
        const slc_type a2 = SLC_TYPE(0.04757383546);
        const slc_type b0 = SLC_TYPE(0.24998368310);
        const slc_type b1 = SLC_TYPE(0.09200180037);
        const slc_type b2 = SLC_TYPE(0.04069697526);
        slc_type ta  = SLC_TYPE(1.0) + y*(a0 + y*(a1 + a2*y));
        slc_type tb  = -y*log(y) * (b0 + y*(b1 + b2*y));
        slc_type val = ta + tb;
        slc_type err = compute_err
                     ? SLC_TYPE(2.0)*SLC_TYPE(SLC_EPSILON)*val
                     : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* General case: E(k) = RF(0, 1−k², 1) − k²/3·RD(0, 1−k², 1) */
    slc_result rf = slc_sf_ellint_RF_r(compute_err, SLC_TYPE(0.0), y, SLC_TYPE(1.0));
    slc_result rd = slc_sf_ellint_RD_r(compute_err, SLC_TYPE(0.0), y, SLC_TYPE(1.0));
    slc_type val  = rf.x - k2/SLC_TYPE(3.0) * rd.x;
    slc_type err  = compute_err ? rf.y + k2/SLC_TYPE(3.0) * rd.y : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_ellint_Ecomp(slc_type k)
{
    return slc_sf_ellint_Ecomp_r(false, k).x;
}

#undef SLC_ELLINT_ERRTOL

#endif
