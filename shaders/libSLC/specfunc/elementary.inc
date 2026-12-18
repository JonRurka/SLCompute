#ifndef _SLC_SPECFUNC_ELEMENTARY_INC_
#define _SLC_SPECFUNC_ELEMENTARY_INC_

DEVICE_FUNC slc_result slc_sf_multiply_r(bool compute_err, slc_type x, slc_type y)
{
    slc_type ax  = FABS(x);
    slc_type ay  = FABS(y);
    slc_type EPS = SLC_TYPE(SLC_EPSILON);

    if(x == SLC_TYPE(0.0) || y == SLC_TYPE(0.0))
    {
        return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0));
    }
    else if((ax <= SLC_TYPE(1.0) && ay >= SLC_TYPE(1.0)) ||
            (ay <= SLC_TYPE(1.0) && ax >= SLC_TYPE(1.0)))
    {
        /* Straddling 1.0 is always safe [GSL elementary.c] */
        slc_type val = x * y;
        slc_type err = compute_err ? SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else
    {
        slc_type f  = SLC_TYPE(1.0) - SLC_TYPE(2.0)*EPS;
        slc_type mn = min(ax, ay);
        slc_type mx = max(ax, ay);
        if(mx < SLC_TYPE(0.9)*SLC_TYPE(SLC_SQRT_MAX) || mn < (f*SLC_TYPE(SLC_MAX))/mx)
        {
            slc_type val = x * y;
            slc_type err = compute_err ? SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
            return SLC_RESULT(val, err); /* underflow produces 0 silently */
        }
        else
        {
            /* Divergence: GSL returns GSL_EOVRFLW; SLC returns NAN */
            return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
        }
    }
}

DEVICE_FUNC slc_type slc_sf_multiply(slc_type x, slc_type y) { return slc_sf_multiply_r(false, x, y).x; }

/* slc_sf_multiply_err_r: (x±dx)·(y±dy) with first-order error propagation.
 * GSL port: elementary.c:68 (gsl_sf_multiply_err_e). */
DEVICE_FUNC slc_result slc_sf_multiply_err_r(bool compute_err, slc_type x, slc_type dx, slc_type y, slc_type dy)
{
    slc_result r = slc_sf_multiply_r(compute_err, x, y);
    r.y += FABS(dx*y) + FABS(dy*x);
    return r;
}
DEVICE_FUNC slc_type slc_sf_multiply_err(slc_type x, slc_type dx, slc_type y, slc_type dy) { return slc_sf_multiply_err_r(false, x, dx, y, dy).x; }

#endif
