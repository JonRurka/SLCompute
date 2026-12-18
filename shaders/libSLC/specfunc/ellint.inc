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

/* slc_sf_ellint_RC_r -- Carlson RC(x,y) = RF(x,y,y) degenerate symmetric form.
 * GSL port: ellint.c:74 (gsl_sf_ellint_RC_e).
 *
 * Preconditions: x ≥ 0, y ≥ 0, x+y ≥ 5·SLC_MIN, max(x,y) < 0.2·SLC_MAX
 *
 * Algorithm: single-variable duplication on s = (y+mu)/mu − 2
 *   mu = (x + 2y) / 3
 *   iterate: lambda = 2√x·√y + y; x,y ← (·+lambda)/4; until |sn| < errtol
 *   s = sn²·(0.3 + sn·(1/7 + sn·(0.375 + sn·9/22)))
 *   val = (1+s)/√mu,  err = ε·|val| */
DEVICE_FUNC slc_result slc_sf_ellint_RC_r(bool compute_err, slc_type x, slc_type y)
{
    const slc_type lolim = SLC_TYPE(5.0) * SLC_TYPE(SLC_MIN);
    const slc_type uplim = SLC_TYPE(0.2) * SLC_TYPE(SLC_MAX);

    if (x < SLC_TYPE(0.0) || y < SLC_TYPE(0.0) || x + y < lolim)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    if (max(x, y) >= uplim)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    const slc_type c1 = SLC_TYPE(1.0 /  7.0);
    const slc_type c2 = SLC_TYPE(9.0 / 22.0);

    slc_type xn = x, yn = y;
    slc_type mu = SLC_TYPE(0.0), sn = SLC_TYPE(0.0);
    bool converged = false;

    for (int n = 0; n < 10000; n++) {
        mu = (xn + yn + yn) / SLC_TYPE(3.0);
        sn = (yn + mu) / mu - SLC_TYPE(2.0);
        if (FABS(sn) < SLC_ELLINT_ERRTOL) { converged = true; break; }
        slc_type lamda = SLC_TYPE(2.0) * sqrt(xn) * sqrt(yn) + yn;
        xn = (xn + lamda) * SLC_TYPE(0.25);
        yn = (yn + lamda) * SLC_TYPE(0.25);
    }

    if (!converged)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type s   = sn * sn * (SLC_TYPE(0.3) + sn * (c1 + sn * (SLC_TYPE(0.375) + sn * c2)));
    slc_type val = (SLC_TYPE(1.0) + s) / sqrt(mu);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_ellint_RC(slc_type x, slc_type y) { return slc_sf_ellint_RC_r(false, x, y).x; }

/* slc_sf_ellint_RJ_r -- Carlson RJ(x,y,z,p) fourth symmetric form.
 * GSL port: ellint.c:242 (gsl_sf_ellint_RJ_e).
 *
 * Preconditions: x,y,z ≥ 0; x+y, x+z, y+z ≥ lolim; p ≥ lolim;
 *                max(x,y,z,p) < uplim
 *   lolim = (5·SLC_MIN)^(1/3),  uplim = 0.3·(0.2·SLC_MAX)^(1/3)
 *
 * Per-iteration: lambda = √x(√y+√z)+√y√z;
 *   alfa = (p(√x+√y+√z) + √x√y√z)²,  beta = p(p+lambda)²
 *   sigma += power4 · RC(alfa, beta);  x,y,z,p ← (·+lambda)/4
 *
 * Final polynomial (c1=3/14, c2=1/3, c3=3/22, c4=3/26):
 *   mu = (x+y+z+2p)/5;  deviations (mu−·)/mu
 *   ea = xd(yd+zd)+yd·zd;  eb = xd·yd·zd;  ec = pd²
 *   e2 = ea−3ec;  e3 = eb+2pd(ea−ec)
 *   s1 = 1+e2(−c1+¾c3·e2−3/2·c4·e3)
 *   s2 = eb(½c2+pd(−2c3+pd·c4))
 *   s3 = pd·ea(c2−pd·c3) − c2·pd·ec
 *   val = 3sigma + power4(s1+s2+s3)/(mu√mu) */
DEVICE_FUNC slc_result slc_sf_ellint_RJ_r(bool compute_err, slc_type x, slc_type y, slc_type z, slc_type p)
{
    const slc_type lolim = pow(SLC_TYPE(5.0) * SLC_TYPE(SLC_MIN), SLC_TYPE(1.0/3.0));
    const slc_type uplim = SLC_TYPE(0.3) * pow(SLC_TYPE(0.2) * SLC_TYPE(SLC_MAX), SLC_TYPE(1.0/3.0));

    if (x < SLC_TYPE(0.0) || y < SLC_TYPE(0.0) || z < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    if (x+y < lolim || x+z < lolim || y+z < lolim || p < lolim)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    if (max(x, max(y, max(z, p))) >= uplim)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    const slc_type c1 = SLC_TYPE(3.0 / 14.0);
    const slc_type c2 = SLC_TYPE(1.0 /  3.0);
    const slc_type c3 = SLC_TYPE(3.0 / 22.0);
    const slc_type c4 = SLC_TYPE(3.0 / 26.0);

    slc_type xn = x, yn = y, zn = z, pn = p;
    slc_type sigma  = SLC_TYPE(0.0);
    slc_type power4 = SLC_TYPE(1.0);
    slc_type mu     = SLC_TYPE(0.0);
    slc_type xndev  = SLC_TYPE(0.0), yndev = SLC_TYPE(0.0);
    slc_type zndev  = SLC_TYPE(0.0), pndev = SLC_TYPE(0.0);
    bool converged = false;

    for (int n = 0; n < 10000; n++) {
        mu    = (xn + yn + zn + pn + pn) * SLC_TYPE(0.2);
        xndev = (mu - xn) / mu;
        yndev = (mu - yn) / mu;
        zndev = (mu - zn) / mu;
        pndev = (mu - pn) / mu;
        if (max(FABS(xndev), max(FABS(yndev), max(FABS(zndev), FABS(pndev)))) < SLC_ELLINT_ERRTOL) {
            converged = true;
            break;
        }
        slc_type xnroot = sqrt(xn);
        slc_type ynroot = sqrt(yn);
        slc_type znroot = sqrt(zn);
        slc_type lamda  = xnroot * (ynroot + znroot) + ynroot * znroot;
        slc_type alfa   = pn * (xnroot + ynroot + znroot) + xnroot * ynroot * znroot;
        alfa = alfa * alfa;
        slc_type beta   = pn * (pn + lamda) * (pn + lamda);
        slc_result rc   = slc_sf_ellint_RC_r(compute_err, alfa, beta);
        if (rc.x != rc.x) /* RC domain error — propagate NaN */
            return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
        sigma  += power4 * rc.x;
        power4 *= SLC_TYPE(0.25);
        xn = (xn + lamda) * SLC_TYPE(0.25);
        yn = (yn + lamda) * SLC_TYPE(0.25);
        zn = (zn + lamda) * SLC_TYPE(0.25);
        pn = (pn + lamda) * SLC_TYPE(0.25);
    }

    if (!converged)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type ea  = xndev * (yndev + zndev) + yndev * zndev;
    slc_type eb  = xndev * yndev * zndev;
    slc_type ec  = pndev * pndev;
    slc_type e2  = ea - SLC_TYPE(3.0) * ec;
    slc_type e3  = eb + SLC_TYPE(2.0) * pndev * (ea - ec);
    slc_type s1  = SLC_TYPE(1.0) + e2 * (-c1 + SLC_TYPE(0.75)*c3*e2 - SLC_TYPE(1.5)*c4*e3);
    slc_type s2  = eb * (SLC_TYPE(0.5)*c2 + pndev * (-c3 - c3 + pndev * c4));
    slc_type s3  = pndev * ea * (c2 - pndev * c3) - c2 * pndev * ec;
    slc_type val = SLC_TYPE(3.0)*sigma + power4*(s1 + s2 + s3) / (mu * sqrt(mu));
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_ellint_RJ(slc_type x, slc_type y, slc_type z, slc_type p) { return slc_sf_ellint_RJ_r(false, x, y, z, p).x; }

/* slc_sf_ellint_Dcomp_r -- D(π/2,k) = RD(0,1−k²,1)/3.
 * GSL port: ellint.c:485 (gsl_sf_ellint_Dcomp_e). [Carlson 1979 (4.3)]
 * Domain: |k| < 1. */
DEVICE_FUNC slc_result slc_sf_ellint_Dcomp_r(bool compute_err, slc_type k)
{
    if (FABS(k) >= SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_type kc2 = SLC_TYPE(1.0) - k*k;
    slc_result rd = slc_sf_ellint_RD_r(compute_err, SLC_TYPE(0.0), kc2, SLC_TYPE(1.0));
    return SLC_RESULT(rd.x / SLC_TYPE(3.0), rd.y / SLC_TYPE(3.0));
}
DEVICE_FUNC slc_type slc_sf_ellint_Dcomp(slc_type k) { return slc_sf_ellint_Dcomp_r(false, k).x; }

/* slc_sf_ellint_Pcomp_r -- Π(n,k) = RF(0,1−k²,1) − n/3·RJ(0,1−k²,1,1+n).
 * GSL port: ellint.c:569 (gsl_sf_ellint_Pcomp_e).
 * Domain: |k| < 1; n > −1 (so that p = 1+n > 0 satisfies RJ lolim). */
DEVICE_FUNC slc_result slc_sf_ellint_Pcomp_r(bool compute_err, slc_type k, slc_type n)
{
    if (FABS(k) >= SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_type kc2 = SLC_TYPE(1.0) - k*k;
    slc_result rf = slc_sf_ellint_RF_r(compute_err, SLC_TYPE(0.0), kc2, SLC_TYPE(1.0));
    slc_result rj = slc_sf_ellint_RJ_r(compute_err, SLC_TYPE(0.0), kc2, SLC_TYPE(1.0), SLC_TYPE(1.0) + n);
    if (rf.x != rf.x || rj.x != rj.x)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_type val = rf.x - (n / SLC_TYPE(3.0)) * rj.x;
    slc_type err = compute_err ? rf.y + FABS(n / SLC_TYPE(3.0)) * rj.y : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_ellint_Pcomp(slc_type k, slc_type n) { return slc_sf_ellint_Pcomp_r(false, k, n).x; }

/* slc_sf_ellint_F_r -- F(φ,k) incomplete elliptic integral of the first kind.
 * GSL port: ellint.c:329 (gsl_sf_ellint_F_e). [Carlson (4.1)]
 *
 * Period-reduce φ to [-π/2, π/2): nc = floor(φ/π + ½), phi_red = φ − nc·π
 *   x = cos²(phi_red),  y = 1 − k²·sin²(phi_red)
 *   val = sin(phi_red)·RF(x, y, 1) + 2·nc·Kcomp(k)
 *   err = |sin|·RF.err + 2|nc|·Kcomp.err + ε|val|
 * Domain: |k| ≤ 1, y ≥ 0. */
DEVICE_FUNC slc_result slc_sf_ellint_F_r(bool compute_err, slc_type phi, slc_type k)
{
    if (FABS(k) > SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    INT nc         = INT(floor(phi / SLC_TYPE(M_PI) + SLC_TYPE(0.5)));
    slc_type phi_r = phi - FLOAT(nc) * SLC_TYPE(M_PI);
    slc_type sp    = sin(phi_r);
    slc_type sp2   = sp * sp;
    slc_type cp2   = SLC_TYPE(1.0) - sp2;
    slc_type y     = SLC_TYPE(1.0) - k*k * sp2;
    if (y < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_result rf  = slc_sf_ellint_RF_r(compute_err, cp2, y, SLC_TYPE(1.0));
    if (rf.x != rf.x)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_type val, err;
    if (nc == 0) {
        val = sp * rf.x;
        err = compute_err ? FABS(sp) * rf.y + SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        slc_result kc = slc_sf_ellint_Kcomp_r(compute_err, k);
        val = sp * rf.x + SLC_TYPE(2.0) * FLOAT(nc) * kc.x;
        err = compute_err ? FABS(sp) * rf.y + SLC_TYPE(2.0) * FABS(FLOAT(nc)) * kc.y
                            + SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_ellint_F(slc_type phi, slc_type k) { return slc_sf_ellint_F_r(false, phi, k).x; }

/* slc_sf_ellint_E_r -- E(φ,k) incomplete elliptic integral of the second kind.
 * GSL port: ellint.c:362 (gsl_sf_ellint_E_e). [Carlson (4.2)]
 *
 * Period-reduce φ identically to F.  Let sp=sin(phi_red), sp2=sp², cp2=1-sp2,
 * y=1-k²sp2.  Then:
 *   core = sp · (RF(cp2,y,1) − k²·sp2/3 · RD(cp2,y,1))
 *   val  = core + 2·nc·Ecomp(k)
 *   err  = |sp|·(RF.err + k²·sp2/3·RD.err) + 2|nc|·Ecomp.err + ε|val|
 * Domain: |k| ≤ 1, y ≥ 0. */
DEVICE_FUNC slc_result slc_sf_ellint_E_r(bool compute_err, slc_type phi, slc_type k)
{
    if (FABS(k) > SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    INT nc         = INT(floor(phi / SLC_TYPE(M_PI) + SLC_TYPE(0.5)));
    slc_type phi_r = phi - FLOAT(nc) * SLC_TYPE(M_PI);
    slc_type sp    = sin(phi_r);
    slc_type sp2   = sp * sp;
    slc_type cp2   = SLC_TYPE(1.0) - sp2;
    slc_type y     = SLC_TYPE(1.0) - k*k * sp2;
    if (y < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_result rf = slc_sf_ellint_RF_r(compute_err, cp2, y, SLC_TYPE(1.0));
    slc_result rd = slc_sf_ellint_RD_r(compute_err, cp2, y, SLC_TYPE(1.0));
    if (rf.x != rf.x || rd.x != rd.x)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_type k2sp2o3 = k*k * sp2 / SLC_TYPE(3.0);
    slc_type core    = sp * (rf.x - k2sp2o3 * rd.x);
    slc_type val, err;
    if (nc == 0) {
        val = core;
        err = compute_err ? FABS(sp) * (rf.y + k2sp2o3 * rd.y)
                            + SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        slc_result ec = slc_sf_ellint_Ecomp_r(compute_err, k);
        val = core + SLC_TYPE(2.0) * FLOAT(nc) * ec.x;
        err = compute_err ? FABS(sp) * (rf.y + k2sp2o3 * rd.y)
                            + SLC_TYPE(2.0) * FABS(FLOAT(nc)) * ec.y
                            + SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_ellint_E(slc_type phi, slc_type k) { return slc_sf_ellint_E_r(false, phi, k).x; }

/* slc_sf_ellint_D_r -- D(φ,k) = sin³(φ)/3 · RD(cos²φ, 1−k²sin²φ, 1).
 * GSL port: ellint.c:452 (gsl_sf_ellint_D_e). [Carlson (4.4)]
 *
 * Period-reduce φ identically to F/E.  Let sp=sin(phi_red), sp2=sp², cp2=1−sp2,
 * y=1−k²sp2.  Then:
 *   core = sp·sp2/3 · RD(cp2, y, 1)
 *   val  = core + 2·nc·Dcomp(k)
 *   err  = |sp·sp2|/3·RD.err + 2|nc|·Dcomp.err + ε|val|
 * Domain: |k| ≤ 1, y ≥ 0. */
DEVICE_FUNC slc_result slc_sf_ellint_D_r(bool compute_err, slc_type phi, slc_type k)
{
    if (FABS(k) > SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    INT nc         = INT(floor(phi / SLC_TYPE(M_PI) + SLC_TYPE(0.5)));
    slc_type phi_r = phi - FLOAT(nc) * SLC_TYPE(M_PI);
    slc_type sp    = sin(phi_r);
    slc_type sp2   = sp * sp;
    slc_type cp2   = SLC_TYPE(1.0) - sp2;
    slc_type y     = SLC_TYPE(1.0) - k*k * sp2;
    if (y < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_result rd  = slc_sf_ellint_RD_r(compute_err, cp2, y, SLC_TYPE(1.0));
    if (rd.x != rd.x)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_type core  = sp * sp2 * rd.x / SLC_TYPE(3.0);
    slc_type val, err;
    if (nc == 0) {
        val = core;
        err = compute_err ? FABS(sp * sp2) * rd.y / SLC_TYPE(3.0)
                            + SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        slc_result dc = slc_sf_ellint_Dcomp_r(compute_err, k);
        val = core + SLC_TYPE(2.0) * FLOAT(nc) * dc.x;
        err = compute_err ? FABS(sp * sp2) * rd.y / SLC_TYPE(3.0)
                            + SLC_TYPE(2.0) * FABS(FLOAT(nc)) * dc.y
                            + SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_ellint_D(slc_type phi, slc_type k) { return slc_sf_ellint_D_r(false, phi, k).x; }

/* slc_sf_ellint_P_r -- Π(φ,k,n) incomplete elliptic integral of the third kind.
 * GSL port: ellint.c:411 (gsl_sf_ellint_P_e). [Carlson (4.3)]
 *
 * Period-reduce φ identically to F/E/D.  Let sp=sin(phi_red), sp2=sp², cp2=1−sp2,
 * y=1−k²sp2, p=1+n·sp2.
 *   core = sp·(RF(cp2,y,1) − n·sp2/3·RJ(cp2,y,1,p))
 *   val  = core + 2·nc·Pcomp(k,−n)   [note: Pcomp takes negated n for periodicity]
 *   err  = |sp|·(RF.err + |n·sp2|/3·RJ.err) + 2|nc|·Pcomp.err + ε|val|
 * Domain: |k| ≤ 1, y ≥ 0, p ≠ 0 (RJ propagates NaN if p ≤ lolim). */
DEVICE_FUNC slc_result slc_sf_ellint_P_r(bool compute_err, slc_type phi, slc_type k, slc_type n)
{
    if (FABS(k) > SLC_TYPE(1.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    INT nc         = INT(floor(phi / SLC_TYPE(M_PI) + SLC_TYPE(0.5)));
    slc_type phi_r = phi - FLOAT(nc) * SLC_TYPE(M_PI);
    slc_type sp    = sin(phi_r);
    slc_type sp2   = sp * sp;
    slc_type cp2   = SLC_TYPE(1.0) - sp2;
    slc_type y     = SLC_TYPE(1.0) - k*k * sp2;
    slc_type p     = SLC_TYPE(1.0) + n * sp2;
    if (y < SLC_TYPE(0.0) || p == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_result rf  = slc_sf_ellint_RF_r(compute_err, cp2, y, SLC_TYPE(1.0));
    slc_result rj  = slc_sf_ellint_RJ_r(compute_err, cp2, y, SLC_TYPE(1.0), p);
    if (rf.x != rf.x || rj.x != rj.x)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
    slc_type nsp2o3 = n * sp2 / SLC_TYPE(3.0);
    slc_type core   = sp * (rf.x - nsp2o3 * rj.x);
    slc_type val, err;
    if (nc == 0) {
        val = core;
        err = compute_err ? FABS(sp) * (rf.y + FABS(nsp2o3) * rj.y)
                            + SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        slc_result pc = slc_sf_ellint_Pcomp_r(compute_err, k, -n); /* negated n for periodicity */
        val = core + SLC_TYPE(2.0) * FLOAT(nc) * pc.x;
        err = compute_err ? FABS(sp) * (rf.y + FABS(nsp2o3) * rj.y)
                            + SLC_TYPE(2.0) * FABS(FLOAT(nc)) * pc.y
                            + SLC_TYPE(SLC_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    }
    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_ellint_P(slc_type phi, slc_type k, slc_type n) { return slc_sf_ellint_P_r(false, phi, k, n).x; }

#undef SLC_ELLINT_ERRTOL

#endif
