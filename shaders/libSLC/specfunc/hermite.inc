#ifndef _SLC_SPECFUNC_HERMITE_INC_
#define _SLC_SPECFUNC_HERMITE_INC_

#ifndef SLC_SF_HERMITE_USE_GPU_IMPL
#define SLC_SF_HERMITE_USE_GPU_IMPL false
#endif

#ifndef SLC_SF_HERMITE_PROB_USE_GPU_IMPL
#define SLC_SF_HERMITE_PROB_USE_GPU_IMPL false
#endif

/* rounds a float to the nearest integer — used by hermite_func scaling path */
#define RND(x) INT(round(x))

DEVICE_FUNC slc_result slc_sf_hermite_r(bool compute_err, slc_int_type n, slc_type x)
{
#ifdef SLC_DOUBLE
    slc_type max_val = SLC_TYPE(SLC_DBL_MAX);
    slc_type eps     = SLC_TYPE(SLC_DBL_EPSILON);
#else
    slc_type max_val = SLC_TYPE(SLC_FLT_MAX);
    slc_type eps     = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    if (n < INT(0)) {
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    } else if (n == INT(0)) {
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    } else if (n == INT(1)) {
        return SLC_RESULT(SLC_TYPE(2.0) * x, SLC_TYPE(0.0));
    } else if (x == SLC_TYPE(0.0)) {
        if (SLC_IS_ODD(n)) {
            return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
        } else {
            /* H_n(0) = (-2)^{n/2} * (n-1)!! */
            slc_int_type m = n >> 1;
            if (n - INT(1) > INT(SLC_SF_DOUBLEFACT_NMAX)) {
                slc_type inf = SLC_IS_ODD(m) ? SLC_NEGINF : SLC_POSINF;
                return SLC_RESULT(inf, SLC_POSINF);
            }
            slc_type f        = pow(SLC_TYPE(2.0), slc_type(m));
            slc_result df     = slc_sf_doublefact_r(compute_err, UINT(n - INT(1)));
            if (df.x > SLC_TYPE(0.9) * max_val / f) {
                slc_type inf = SLC_IS_ODD(m) ? SLC_NEGINF : SLC_POSINF;
                return SLC_RESULT(inf, SLC_POSINF);
            }
            slc_type val = df.x * f;
            slc_type err = compute_err ? df.y * f : SLC_TYPE(0.0);
            if (SLC_IS_ODD(m)) val = -val;
            return SLC_RESULT(val, err);
        }
    } else {
        /* upward recurrence: H_{j+1} = 2x*H_j - 2j*H_{j-1} */
        slc_type two_x     = SLC_TYPE(2.0) * x;
        slc_type abs_two_x = FABS(two_x);
        slc_type thresh1   = abs_two_x > SLC_TYPE(1.0)
                             ? SLC_TYPE(0.9) * max_val / abs_two_x
                             : max_val;
        slc_type thresh2   = SLC_TYPE(0.9) * max_val / SLC_TYPE(2.0);

        slc_type p_n0 = SLC_TYPE(1.0);
        slc_type p_n1 = two_x;
        slc_type p_n  = p_n1;
        slc_type e_n0 = eps;
        slc_type e_n1 = SLC_TYPE(2.0) * FABS(x) * eps;
        slc_type e_n  = e_n1;

        for (int j = 1; j <= n - INT(1); j++) {
            if (FABS(p_n1) > thresh1 || FABS(p_n0) > thresh2 / slc_type(j)) {
                return SLC_RESULT(SLC_POSINF, SLC_POSINF);
            }
            p_n  = two_x * p_n1 - SLC_TYPE(2.0) * slc_type(j) * p_n0;
            p_n0 = p_n1;
            p_n1 = p_n;
            e_n  = SLC_TYPE(2.0) * (FABS(x) * e_n1 + slc_type(j) * e_n0);
            e_n0 = e_n1;
            e_n1 = e_n;
        }
        slc_type err = compute_err ? e_n + FABS(p_n) * eps : SLC_TYPE(0.0);
        return SLC_RESULT(p_n, err);
    }
}
DEVICE_FUNC slc_type slc_sf_hermite(slc_int_type n, slc_type x) { return slc_sf_hermite_r(false, n, x).x; }

DEVICE_FUNC slc_result slc_sf_hermite_prob_r(bool compute_err, slc_int_type n, slc_type x)
{
#ifdef SLC_DOUBLE
    slc_type max_val = SLC_TYPE(SLC_DBL_MAX);
    slc_type eps     = SLC_TYPE(SLC_DBL_EPSILON);
#else
    slc_type max_val = SLC_TYPE(SLC_FLT_MAX);
    slc_type eps     = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    if (n < INT(0)) {
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    } else if (n == INT(0)) {
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));
    } else if (n == INT(1)) {
        return SLC_RESULT(x, SLC_TYPE(0.0));
    } else if (x == SLC_TYPE(0.0)) {
        if (SLC_IS_ODD(n)) {
            return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
        } else {
            /* He_n(0) = (-1)^{n/2} * (n-1)!! */
            if (n - INT(1) > INT(SLC_SF_DOUBLEFACT_NMAX)) {
                slc_type inf = SLC_IS_ODD(n / INT(2)) ? SLC_NEGINF : SLC_POSINF;
                return SLC_RESULT(inf, SLC_POSINF);
            }
            slc_result df = slc_sf_doublefact_r(compute_err, UINT(n - INT(1)));
            slc_type val  = SLC_IS_ODD(n / INT(2)) ? -df.x : df.x;
            slc_type err  = compute_err ? df.y : SLC_TYPE(0.0);
            return SLC_RESULT(val, err);
        }
    } else {
        /* upward recurrence: He_{j+1} = x*He_j - j*He_{j-1} */
        slc_type abs_x  = FABS(x);
        slc_type thresh1 = abs_x > SLC_TYPE(1.0)
                           ? SLC_TYPE(0.9) * max_val / abs_x
                           : max_val;
        slc_type thresh2 = SLC_TYPE(0.9) * max_val;

        slc_type p_n0 = SLC_TYPE(1.0);
        slc_type p_n1 = x;
        slc_type p_n  = p_n1;
        slc_type e_n0 = eps;
        slc_type e_n1 = abs_x * eps;
        slc_type e_n  = e_n1;

        for (int j = 1; j < n; j++) {
            if (FABS(p_n1) > thresh1 || FABS(p_n0) > thresh2 / slc_type(j)) {
                return SLC_RESULT(SLC_POSINF, SLC_POSINF);
            }
            p_n  = x * p_n1 - slc_type(j) * p_n0;
            p_n0 = p_n1;
            p_n1 = p_n;
            e_n  = abs_x * e_n1 + slc_type(j) * e_n0;
            e_n0 = e_n1;
            e_n1 = e_n;
        }
        slc_type err = compute_err ? e_n + FABS(p_n) * eps : SLC_TYPE(0.0);
        return SLC_RESULT(p_n, err);
    }
}
DEVICE_FUNC slc_type slc_sf_hermite_prob(slc_int_type n, slc_type x) { return slc_sf_hermite_prob_r(false, n, x).x; }

#undef RND

#endif
