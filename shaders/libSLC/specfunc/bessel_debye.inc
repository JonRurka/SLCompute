#ifndef _SLC_SPECFUNC_BESSEL_DEBYE_INC_
#define _SLC_SPECFUNC_BESSEL_DEBYE_INC_

/* Debye polynomial helpers for the uniform asymptotic series (A&S 9.3.9–10).
 * GSL reference: bessel.c (debye_u1 .. debye_u5).
 * Each function takes t = 1/sqrt(1+z²) and returns the polynomial value.
 * GSL passes tpow[0..15] arrays; here each power is computed on demand via
 * Horner-like factoring, which avoids array allocation in GLSL. */

DEVICE_FUNC slc_type slc_debye_u1(slc_type t) {
    slc_type t2 = t * t;
    return t * (SLC_TYPE(3.0) - SLC_TYPE(5.0)*t2) / SLC_TYPE(24.0);
}

DEVICE_FUNC slc_type slc_debye_u2(slc_type t) {
    slc_type t2 = t * t;
    return t2 * (SLC_TYPE(81.0) + t2*(-SLC_TYPE(462.0) + SLC_TYPE(385.0)*t2)) / SLC_TYPE(1152.0);
}

DEVICE_FUNC slc_type slc_debye_u3(slc_type t) {
    slc_type t2 = t * t;
    return t2*t * (SLC_TYPE(30375.0) + t2*(-SLC_TYPE(369603.0) + t2*(SLC_TYPE(765765.0) - SLC_TYPE(425425.0)*t2))) / SLC_TYPE(414720.0);
}

DEVICE_FUNC slc_type slc_debye_u4(slc_type t) {
    slc_type t2 = t * t;
    return t2*t2 * (SLC_TYPE(4465125.0) + t2*(-SLC_TYPE(94121676.0) + t2*(SLC_TYPE(349922430.0) + t2*(-SLC_TYPE(446185740.0) + SLC_TYPE(185910725.0)*t2)))) / SLC_TYPE(39813120.0);
}

DEVICE_FUNC slc_type slc_debye_u5(slc_type t) {
    slc_type t2 = t * t;
    return t2*t2*t * (SLC_TYPE(1519035525.0) + t2*(-SLC_TYPE(49286948607.0) + t2*(SLC_TYPE(284499769554.0) + t2*(-SLC_TYPE(614135872350.0) + t2*(SLC_TYPE(566098157625.0) - SLC_TYPE(188699385875.0)*t2))))) / SLC_TYPE(6688604160.0);
}

#endif /* _SLC_SPECFUNC_BESSEL_DEBYE_INC_ */
