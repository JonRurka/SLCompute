#ifndef _SLC_SPECFUNC_ELLJAC_INC_
#define _SLC_SPECFUNC_ELLJAC_INC_

/* slc_sf_elljac_r: Jacobi elliptic functions sn(u,m), cn(u,m), dn(u,m).
 * GSL port: elljac.c (gsl_sf_elljac_e).
 *
 * Returns .val = slc_vec3_type(sn, cn, dn); .err = (0,0,0) — GSL provides no
 * per-output error estimate (outputs are raw double*, not gsl_sf_result*).
 *
 * No GPU/GSL split: the Bulirsch AGM algorithm uses only hardware built-ins
 * (sin, cos, sqrt, tanh, cosh) so the same implementation runs on all paths. */
DEVICE_FUNC slc_vec3_result slc_sf_elljac_r(bool compute_err, slc_type u, slc_type m)
{
    slc_vec3_type zer3 = slc_vec3_type(SLC_TYPE(0.0), SLC_TYPE(0.0), SLC_TYPE(0.0));

    if (FABS(m) > SLC_TYPE(1.0))
        return slc_vec3_result(slc_vec3_type(SLC_NAN, SLC_NAN, SLC_NAN), zer3);

    if (FABS(m) < SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON))
        return slc_vec3_result(slc_vec3_type(sin(u), cos(u), SLC_TYPE(1.0)), zer3);

    if (FABS(m - SLC_TYPE(1.0)) < SLC_TYPE(2.0) * SLC_TYPE(SLC_EPSILON))
    {
        slc_type cn = SLC_TYPE(1.0) / cosh(u);
        return slc_vec3_result(slc_vec3_type(tanh(u), cn, cn), zer3);
    }

    /* Bulirsch AGM: Algorithm 5, Numerische Mathematik 7, 78-90 (1965). */
    const int N = 16;
    slc_type mu[16];
    slc_type nu[16];
    slc_type c[16];
    slc_type d[16];

    mu[0] = SLC_TYPE(1.0);
    nu[0] = sqrt(SLC_TYPE(1.0) - m);

    int n = 0;
    while (FABS(mu[n] - nu[n]) > SLC_TYPE(4.0) * SLC_TYPE(SLC_EPSILON) * FABS(mu[n] + nu[n]))
    {
        mu[n+1] = SLC_TYPE(0.5) * (mu[n] + nu[n]);
        nu[n+1] = sqrt(mu[n] * nu[n]);
        n++;
        if (n >= N - 1) break;
    }

    slc_type sin_umu = sin(u * mu[n]);
    slc_type cos_umu = cos(u * mu[n]);

    slc_type sn, cn, dn;

    if (FABS(sin_umu) < FABS(cos_umu))
    {
        /* |sin| < |cos|: compute via sn(K−u)/cn(K−u)/dn(K−u) for stability */
        slc_type t = sin_umu / cos_umu;
        c[n] = mu[n] * t;
        d[n] = SLC_TYPE(1.0);
        for (int k = n; k > 0; k--)
        {
            c[k-1] = d[k] * c[k];
            slc_type r = (c[k] * c[k]) / mu[k];
            d[k-1] = (r + nu[k-1]) / (r + mu[k-1]);
        }
        slc_type hypot_cn = sqrt(SLC_TYPE(1.0) + c[0]*c[0]);
        dn = sqrt(SLC_TYPE(1.0) - m) / d[0];
        cn = dn * SLC_SIGN(cos_umu) / hypot_cn;
        sn = cn * c[0] / sqrt(SLC_TYPE(1.0) - m);
    }
    else
    {
        slc_type t = cos_umu / sin_umu;
        c[n] = mu[n] * t;
        d[n] = SLC_TYPE(1.0);
        for (int k = n; k > 0; k--)
        {
            c[k-1] = d[k] * c[k];
            slc_type r = (c[k] * c[k]) / mu[k];
            d[k-1] = (r + nu[k-1]) / (r + mu[k-1]);
        }
        slc_type hypot_sn = sqrt(SLC_TYPE(1.0) + c[0]*c[0]);
        dn = d[0];
        sn = SLC_SIGN(sin_umu) / hypot_sn;
        cn = c[0] * sn;
    }

    return slc_vec3_result(slc_vec3_type(sn, cn, dn), zer3);
}
DEVICE_FUNC slc_vec3_type slc_sf_elljac(slc_type u, slc_type m) { return slc_sf_elljac_r(false, u, m).val; }

#endif
