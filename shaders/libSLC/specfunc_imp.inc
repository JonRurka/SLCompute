#ifndef _SLC_SPECFUNC_IMP_INC_
#define _SLC_SPECFUNC_IMP_INC_

#define INCLUDE_COMPLEX_ACCESSORS 1

#include "slc_core.inc"
#include "specfunc.inc"
#include "standard_buffers.inc"


// Function IDs

// Trigonometric special functions (gsl_sf_trig)
#define FUNC_ID_SF_SIN                      1
#define FUNC_ID_SF_COS                      2
#define FUNC_ID_SF_SINC                     3
#define FUNC_ID_SF_LNSINH                   4
#define FUNC_ID_SF_LNCOSH                   5
#define FUNC_ID_SF_ANGLE_RESTRICT_SYMM      6
#define FUNC_ID_SF_ANGLE_RESTRICT_POS       7
#define FUNC_ID_SF_POLAR_TO_RECT            152
#define FUNC_ID_SF_RECT_TO_POLAR            153
#define FUNC_ID_SF_COMPLEX_SIN              154
#define FUNC_ID_SF_COMPLEX_COS              155
#define FUNC_ID_SF_COMPLEX_LOGSIN           156

// Exact sin/cos at multiples of π (gsl_sf_sincos_pi)
#define FUNC_ID_SF_SIN_PI                   71
#define FUNC_ID_SF_COS_PI                   72

// Dawson integral (gsl_sf_dawson)
#define FUNC_ID_SF_DAWSON                   73

// Clausen integral (gsl_sf_clausen)
#define FUNC_ID_SF_CLAUSEN                  74

// Dilogarithm (gsl_sf_dilog)
#define FUNC_ID_SF_DILOG                    75
#define FUNC_ID_SF_COMPLEX_DILOG            157

// Lambert W functions (gsl_sf_lambert)
#define FUNC_ID_SF_LAMBERT_W0               76
#define FUNC_ID_SF_LAMBERT_WM1              77

// Synchrotron functions (gsl_sf_synchrotron)
#define FUNC_ID_SF_SYNCHROTRON_1            78
#define FUNC_ID_SF_SYNCHROTRON_2            79

// Exponential special functions (gsl_sf_exp)
#define FUNC_ID_SF_EXP                      8
#define FUNC_ID_SF_EXPM1                    9
#define FUNC_ID_SF_EXPREL                   10
#define FUNC_ID_SF_EXPREL_2                 11
#define FUNC_ID_SF_EXPREL_N                 12
#define FUNC_ID_SF_EXP_MULT                 13

// Logarithm special functions (gsl_sf_log)
#define FUNC_ID_SF_LOG                      12
#define FUNC_ID_SF_LOG_ABS                  13
#define FUNC_ID_SF_LOG_1PLUSX               14
#define FUNC_ID_SF_LOG_1PLUSX_MX            15
#define FUNC_ID_SF_COMPLEX_LOG              158

// Error functions (gsl_sf_erf)
#define FUNC_ID_SF_ERFC                     16
#define FUNC_ID_SF_LOG_ERFC                 17
#define FUNC_ID_SF_ERF                      18
#define FUNC_ID_SF_ERF_Z                    19
#define FUNC_ID_SF_ERF_Q                    20
#define FUNC_ID_SF_HAZARD                   21

// Bessel functions (gsl_sf_bessel)
#define FUNC_ID_SF_BESSEL_J0                22
#define FUNC_ID_SF_BESSEL_J1                23
#define FUNC_ID_SF_BESSEL_Y0                24
#define FUNC_ID_SF_BESSEL_Y1                25
#define FUNC_ID_SF_BESSEL_I0                26
#define FUNC_ID_SF_BESSEL_I1                27
#define FUNC_ID_SF_BESSEL_K0                28
#define FUNC_ID_SF_BESSEL_K1                29
#define FUNC_ID_SF_BESSEL_I0_SCALED         30
#define FUNC_ID_SF_BESSEL_I1_SCALED         31
#define FUNC_ID_SF_BESSEL_K0_SCALED         32
#define FUNC_ID_SF_BESSEL_K1_SCALED         33
#define FUNC_ID_SF_BESSEL_j0                34
#define FUNC_ID_SF_BESSEL_j1                35
#define FUNC_ID_SF_BESSEL_y0                36
#define FUNC_ID_SF_BESSEL_y1                37
#define FUNC_ID_SF_BESSEL_ZERO_J0           88
#define FUNC_ID_SF_BESSEL_ZERO_J1           89
#define FUNC_ID_SF_BESSEL_JN                101
#define FUNC_ID_SF_BESSEL_YN                102
#define FUNC_ID_SF_BESSEL_IN                103
#define FUNC_ID_SF_BESSEL_KN                104
#define FUNC_ID_SF_BESSEL_IN_SCALED         105
#define FUNC_ID_SF_BESSEL_jl                106
#define FUNC_ID_SF_BESSEL_yl                107
#define FUNC_ID_SF_BESSEL_il_SCALED         108
#define FUNC_ID_SF_BESSEL_kl_SCALED         109

// Airy functions (gsl_sf_airy)
#define FUNC_ID_SF_AIRY_AI                  110
#define FUNC_ID_SF_AIRY_BI                  111
#define FUNC_ID_SF_AIRY_AI_DERIV            112
#define FUNC_ID_SF_AIRY_BI_DERIV            113
#define FUNC_ID_SF_AIRY_AI_SCALED           114
#define FUNC_ID_SF_AIRY_BI_SCALED           115
#define FUNC_ID_SF_AIRY_AI_DERIV_SCALED     116
#define FUNC_ID_SF_AIRY_BI_DERIV_SCALED     117
#define FUNC_ID_SF_AIRY_ZERO_AI             118
#define FUNC_ID_SF_AIRY_ZERO_BI             119

// Transport functions (gsl_sf_transport)
#define FUNC_ID_SF_TRANSPORT_2              38
#define FUNC_ID_SF_TRANSPORT_3              39
#define FUNC_ID_SF_TRANSPORT_4              40
#define FUNC_ID_SF_TRANSPORT_5              41

// Debye functions (gsl_sf_debye)
#define FUNC_ID_SF_DEBYE_1                  42
#define FUNC_ID_SF_DEBYE_2                  43
#define FUNC_ID_SF_DEBYE_3                  44
#define FUNC_ID_SF_DEBYE_4                  45
#define FUNC_ID_SF_DEBYE_5                  46
#define FUNC_ID_SF_DEBYE_6                  47

// Gamma functions (gsl_sf_gamma)
#define FUNC_ID_SF_LNGAMMA                  48
#define FUNC_ID_SF_GAMMA                    57
#define FUNC_ID_SF_GAMMASTAR                58
#define FUNC_ID_SF_GAMMAINV                 59
#define FUNC_ID_SF_FACT                     80
#define FUNC_ID_SF_DOUBLEFACT               81
#define FUNC_ID_SF_LNFACT                   82
#define FUNC_ID_SF_LNDOUBLEFACT             83
#define FUNC_ID_SF_LNBETA                   92
#define FUNC_ID_SF_BETA                     93
#define FUNC_ID_SF_LNPOCH                   94
#define FUNC_ID_SF_POCH                     95
#define FUNC_ID_SF_POCHREL                  96
#define FUNC_ID_SF_GAMMA_INC                97
#define FUNC_ID_SF_GAMMA_INC_Q              98
#define FUNC_ID_SF_GAMMA_INC_P              99
#define FUNC_ID_SF_LNGAMMA_SGN              100
#define FUNC_ID_SF_LNGAMMA_COMPLEX          181
#define FUNC_ID_SF_LNCHOOSE                 149
#define FUNC_ID_SF_CHOOSE                   150

// Psi / Polygamma functions (gsl_sf_psi)
#define FUNC_ID_SF_PSI                      60
#define FUNC_ID_SF_PSI_1                    61
#define FUNC_ID_SF_PSI_1PIY                 62
#define FUNC_ID_SF_PSI_INT                  86
#define FUNC_ID_SF_PSI_1_INT                87

// Eta / Zeta functions (gsl_sf_zeta)
#define FUNC_ID_SF_ZETA                     63
#define FUNC_ID_SF_ZETAM1                   64
#define FUNC_ID_SF_ETA                      65
#define FUNC_ID_SF_ETA_INT                  49
#define FUNC_ID_SF_ZETA_INT                 84
#define FUNC_ID_SF_ZETAM1_INT               85
#define FUNC_ID_SF_HZETA                    136

// Hermite polynomials (gsl_sf_hermite)
#define FUNC_ID_SF_HERMITE                  90
#define FUNC_ID_SF_HERMITE_PROB             91

// Legendre polynomials (gsl_sf_legendre)
#define FUNC_ID_SF_LEGENDRE_P1              66
#define FUNC_ID_SF_LEGENDRE_P2              67
#define FUNC_ID_SF_LEGENDRE_P3              68
#define FUNC_ID_SF_LEGENDRE_Q0              69
#define FUNC_ID_SF_LEGENDRE_Q1              70
#define FUNC_ID_SF_LEGENDRE_PL              71
#define FUNC_ID_SF_LEGENDRE_QL              72

// Gegenbauer polynomials (gsl_sf_gegenbauer)
#define FUNC_ID_SF_GEGENPOLY_1              139
#define FUNC_ID_SF_GEGENPOLY_2              140
#define FUNC_ID_SF_GEGENPOLY_3              141

// Laguerre polynomials (gsl_sf_laguerre)
#define FUNC_ID_SF_LAGUERRE_1               142
#define FUNC_ID_SF_LAGUERRE_2               143
#define FUNC_ID_SF_LAGUERRE_3               144

// Elliptic integrals (gsl_sf_ellint)
#define FUNC_ID_SF_ELLINT_KCOMP             145
#define FUNC_ID_SF_ELLINT_ECOMP             146
#define FUNC_ID_SF_ELLINT_RC                161
#define FUNC_ID_SF_ELLINT_RJ                162
#define FUNC_ID_SF_ELLINT_RF                163
#define FUNC_ID_SF_ELLINT_RD                164
#define FUNC_ID_SF_ELLINT_DCOMP             165
#define FUNC_ID_SF_ELLINT_PCOMP             166
#define FUNC_ID_SF_ELLINT_F                 167
#define FUNC_ID_SF_ELLINT_E                 168
#define FUNC_ID_SF_ELLINT_D                 169
#define FUNC_ID_SF_ELLINT_P                 170

// Hypergeometric functions (gsl_sf_hyperg)
#define FUNC_ID_SF_HYPERG_0F1               173
#define FUNC_ID_SF_HYPERG_1F1_INT           171
#define FUNC_ID_SF_HYPERG_U_INT             172
#define FUNC_ID_SF_HYPERG_1F1               174
#define FUNC_ID_SF_HYPERG_U                 175
#define FUNC_ID_SF_HYPERG_2F0               176
#define FUNC_ID_SF_HYPERG_2F1               177
#define FUNC_ID_SF_HYPERG_2F1_CONJ          178
#define FUNC_ID_SF_HYPERG_2F1_RENORM        179
#define FUNC_ID_SF_HYPERG_2F1_CONJ_RENORM   180

// Jacobi elliptic functions (gsl_sf_elljac)
#define FUNC_ID_SF_ELLJAC                   160

// Mathieu characteristic values (gsl_sf_mathieu)
#define FUNC_ID_SF_MATHIEU_A                147
#define FUNC_ID_SF_MATHIEU_B                148

// Elementary functions (gsl_sf_elementary)
#define FUNC_ID_SF_MULTIPLY                 132
#define FUNC_ID_SF_POW_INT                  133
#define FUNC_ID_SF_MULTIPLY_ERR             159

// Exponential integral functions (gsl_sf_expint)
#define FUNC_ID_SF_EXPINT_E1                120
#define FUNC_ID_SF_EXPINT_E2                121
#define FUNC_ID_SF_EXPINT_E1_SCALED         122
#define FUNC_ID_SF_EXPINT_E2_SCALED         123
#define FUNC_ID_SF_EXPINT_EI                124
#define FUNC_ID_SF_EXPINT_EI_SCALED         125
#define FUNC_ID_SF_EXPINT_EN                134
#define FUNC_ID_SF_EXPINT_EN_SCALED         135
#define FUNC_ID_SF_SHI                      126
#define FUNC_ID_SF_CHI                      127
#define FUNC_ID_SF_EXPINT_3                 128
#define FUNC_ID_SF_SI                       129
#define FUNC_ID_SF_CI                       130
#define FUNC_ID_SF_ATANINT                  131

// Fermi-Dirac functions (gsl_sf_fermi_dirac)
#define FUNC_ID_SF_FERMI_DIRAC_M1           50
#define FUNC_ID_SF_FERMI_DIRAC_0            51
#define FUNC_ID_SF_FERMI_DIRAC_1            52
#define FUNC_ID_SF_FERMI_DIRAC_2            53
#define FUNC_ID_SF_FERMI_DIRAC_MHALF        54
#define FUNC_ID_SF_FERMI_DIRAC_HALF         55
#define FUNC_ID_SF_FERMI_DIRAC_3HALF        56
#define FUNC_ID_SF_FERMI_DIRAC_INT          137
#define FUNC_ID_SF_FERMI_DIRAC_INC_0        138

// Coulomb functions (gsl_sf_coulomb)
#define FUNC_ID_SF_HYDROGENICR_1            151




// Combinations of result buffers, and parameter type presets

#define FLT_EXECUTE_INT1(func, idx)\
    write_res_float(idx,            \
        func(                       \
            INT(Get_Float(1, idx))  \
            )                       \
        );

#define FLT_EXECUTE_UINT1(func, idx)\
    write_res_float(idx,             \
        func(                        \
            UINT(Get_Float(1, idx))  \
            )                        \
        );

#define FLT_EXECUTE_UINT2(func, idx)\
    write_res_float(idx,             \
        func(                        \
            UINT(Get_Float(1, idx)), \
            UINT(Get_Float(2, idx))  \
            )                        \
        );

#define FLT_EXECUTE_GPU_FLT1(func, idx)\
    write_res_float(idx,        \
        func(                   \
            true,               \
            Get_Float(1, idx)   \
            )                   \
        );

#define FLT_EXECUTE_FLT1(func, idx)\
    write_res_float(idx,        \
        func(                   \
            Get_Float(1, idx)   \
            )                   \
        );

#define FLT_EXECUTE_FLT2(func, idx)\
    write_res_float(idx,          \
        func(                     \
            Get_Float(1, idx),    \
            Get_Float(2, idx)     \
            )                     \
        );

#define FLT_EXECUTE_FLT3(func, idx)\
    write_res_float(idx,          \
        func(                     \
            Get_Float(1, idx),    \
            Get_Float(2, idx),    \
            Get_Float(3, idx)     \
            )                     \
        );

#define FLT_EXECUTE_FLT4(func, idx)\
    write_res_float(idx,          \
        func(                     \
            Get_Float(1, idx),    \
            Get_Float(2, idx),    \
            Get_Float(3, idx),    \
            Get_Float(4, idx)     \
            )                     \
        );

#define FVEC2_EXECUTE_FLT1(func, idx)\
    write_res_fvec2(idx,          \
        func(                     \
            Get_Float(1, idx)     \
            )                     \
        );

#define FVEC2_EXECUTE_GPU_FLT2(func, idx)\
    write_res_fvec2(idx,          \
        func(                     \
            true,                 \
            Get_Float(1, idx),    \
            Get_Float(2, idx)     \
            )                     \
        );

#define FVEC2_EXECUTE_FLT2(func, idx)\
    write_res_fvec2(idx,          \
        func(                     \
            Get_Float(1, idx),    \
            Get_Float(2, idx)     \
            )                     \
        );

#define FVEC3_EXECUTE_FLT2(func, idx)\
    write_res_fvec3(idx,          \
        func(                     \
            Get_Float(1, idx),    \
            Get_Float(2, idx)     \
            )                     \
        );

#define FLT_EXECUTE_CPX1(func, idx)\
    write_res_float(idx,        \
        func(                   \
            Get_Complex(1, idx) \
            )                   \
        );

#define FLT_EXECUTE_INT1_FLT1(func, idx)\
    write_res_float(idx,              \
        func(                         \
            INT(Get_Float(1, idx)),   \
            Get_Float(2, idx)         \
            )                         \
        );

#define FLT_EXECUTE_FLT1_INT1(func, idx)\
    write_res_float(idx,              \
        func(                         \
            Get_Float(1, idx),        \
            INT(Get_Float(2, idx))    \
            )                         \
        );

#define FLT_EXECUTE_INT2_FLT1(func, idx)\
    write_res_float(idx,              \
        func(                         \
            INT(Get_Float(1, idx)),   \
            INT(Get_Float(2, idx)),   \
            Get_Float(3, idx)         \
            )                         \
        );




// Function implementations

// Trigonometric special functions
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_sin)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_cos)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_sinc)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_lnsinh)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_lncosh)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1,   slc_sf_angle_restrict_symm)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1,   slc_sf_angle_restrict_pos)
IMPLEMENT(FVEC2_EXECUTE_GPU_FLT2, slc_sf_polar_to_rect)
IMPLEMENT(FVEC2_EXECUTE_GPU_FLT2, slc_sf_rect_to_polar)
IMPLEMENT(FVEC2_EXECUTE_GPU_FLT2, slc_sf_complex_sin)
IMPLEMENT(FVEC2_EXECUTE_GPU_FLT2, slc_sf_complex_cos)
IMPLEMENT(FVEC2_EXECUTE_GPU_FLT2, slc_sf_complex_logsin)

// Exact sin/cos at multiples of π
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_sin_pi)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_cos_pi)

// Dawson integral
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_dawson)

// Clausen integral
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_clausen)

// Dilogarithm
IMPLEMENT(FLT_EXECUTE_FLT1,   slc_sf_dilog)
IMPLEMENT(FVEC2_EXECUTE_FLT2, slc_sf_complex_dilog)

// Lambert W functions
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_lambert_W0)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_lambert_Wm1)

// Synchrotron functions
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_synchrotron_1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_synchrotron_2)

// Airy functions
IMPLEMENT(FLT_EXECUTE_FLT1,  slc_sf_airy_Ai)
IMPLEMENT(FLT_EXECUTE_FLT1,  slc_sf_airy_Bi)
IMPLEMENT(FLT_EXECUTE_FLT1,  slc_sf_airy_Ai_deriv)
IMPLEMENT(FLT_EXECUTE_FLT1,  slc_sf_airy_Bi_deriv)
IMPLEMENT(FLT_EXECUTE_FLT1,  slc_sf_airy_Ai_scaled)
IMPLEMENT(FLT_EXECUTE_FLT1,  slc_sf_airy_Bi_scaled)
IMPLEMENT(FLT_EXECUTE_FLT1,  slc_sf_airy_Ai_deriv_scaled)
IMPLEMENT(FLT_EXECUTE_FLT1,  slc_sf_airy_Bi_deriv_scaled)
IMPLEMENT(FLT_EXECUTE_UINT1, slc_sf_airy_zero_Ai)
IMPLEMENT(FLT_EXECUTE_UINT1, slc_sf_airy_zero_Bi)

// Exponential special functions
IMPLEMENT(FLT_EXECUTE_FLT1,  slc_sf_exp)
IMPLEMENT(FLT_EXECUTE_FLT2,  slc_sf_exp_mult)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_expm1)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1,  slc_sf_exprel)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1,  slc_sf_exprel_2)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_exprel_n)

// Logarithm special functions
IMPLEMENT(FLT_EXECUTE_FLT1,     slc_sf_log)
IMPLEMENT(FLT_EXECUTE_FLT1,     slc_sf_log_abs)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_log_1plusx)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_log_1plusx_mx)
IMPLEMENT(FVEC2_EXECUTE_GPU_FLT2, slc_sf_complex_log)

// Error functions
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_erfc)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_log_erfc)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_erf)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_erf_Z)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_erf_Q)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_hazard)

// Bessel functions
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_J0)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_J1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_Y0)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_Y1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_I0)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_I1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_K0)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_K1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_I0_scaled)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_I1_scaled)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_K0_scaled)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_K1_scaled)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_j0)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_j1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_y0)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_bessel_y1)
IMPLEMENT(FLT_EXECUTE_UINT1,     slc_sf_bessel_zero_J0)
IMPLEMENT(FLT_EXECUTE_UINT1,     slc_sf_bessel_zero_J1)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_bessel_Jn)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_bessel_Yn)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_bessel_In)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_bessel_Kn)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_bessel_In_scaled)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_bessel_jl)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_bessel_yl)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_bessel_il_scaled)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_bessel_kl_scaled)

// Transport functions
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_transport_2)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_transport_3)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_transport_4)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_transport_5)

// Debye functions
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_debye_1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_debye_2)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_debye_3)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_debye_4)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_debye_5)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_debye_6)

// Gamma functions
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_lngamma)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_gamma)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_gammastar)
IMPLEMENT(FLT_EXECUTE_GPU_FLT1, slc_sf_gammainv)
IMPLEMENT(FLT_EXECUTE_UINT1,    slc_sf_fact)
IMPLEMENT(FLT_EXECUTE_UINT1,    slc_sf_doublefact)
IMPLEMENT(FLT_EXECUTE_UINT1,    slc_sf_lnfact)
IMPLEMENT(FLT_EXECUTE_UINT1,    slc_sf_lndoublefact)
IMPLEMENT(FLT_EXECUTE_UINT2,    slc_sf_lnchoose)
IMPLEMENT(FLT_EXECUTE_UINT2,    slc_sf_choose)
IMPLEMENT(FLT_EXECUTE_FLT2,     slc_sf_lnbeta)
IMPLEMENT(FLT_EXECUTE_FLT2,     slc_sf_beta)
IMPLEMENT(FLT_EXECUTE_FLT2,     slc_sf_lnpoch)
IMPLEMENT(FLT_EXECUTE_FLT2,     slc_sf_poch)
IMPLEMENT(FLT_EXECUTE_FLT2,     slc_sf_pochrel)
IMPLEMENT(FLT_EXECUTE_FLT2,     slc_sf_gamma_inc)
IMPLEMENT(FLT_EXECUTE_FLT2,     slc_sf_gamma_inc_Q)
IMPLEMENT(FLT_EXECUTE_FLT2,     slc_sf_gamma_inc_P)
IMPLEMENT(FVEC2_EXECUTE_FLT1,   slc_sf_lngamma_sgn)
IMPLEMENT(FVEC2_EXECUTE_FLT2,   slc_sf_lngamma_complex)

// Psi / Polygamma functions
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_psi)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_psi_1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_psi_1piy)
IMPLEMENT(FLT_EXECUTE_INT1, slc_sf_psi_int)
IMPLEMENT(FLT_EXECUTE_INT1, slc_sf_psi_1_int)

// Eta / Zeta functions
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_zeta)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_zetam1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_eta)
IMPLEMENT(FLT_EXECUTE_INT1, slc_sf_eta_int)
IMPLEMENT(FLT_EXECUTE_INT1, slc_sf_zeta_int)
IMPLEMENT(FLT_EXECUTE_INT1, slc_sf_zetam1_int)
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_hzeta)

// Hermite polynomials
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_hermite)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_hermite_prob)

// Legendre polynomials
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_legendre_P1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_legendre_P2)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_legendre_P3)
IMPLEMENT(FLT_EXECUTE_FLT1,      slc_sf_legendre_Q0)
IMPLEMENT(FLT_EXECUTE_FLT1,      slc_sf_legendre_Q1)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_legendre_Pl)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_legendre_Ql)

// Gegenbauer polynomials
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_gegenpoly_1)
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_gegenpoly_2)
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_gegenpoly_3)

// Laguerre polynomials
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_laguerre_1)
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_laguerre_2)
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_laguerre_3)

// Elliptic integrals
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_ellint_Kcomp)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_ellint_Ecomp)
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_ellint_RC)
IMPLEMENT(FLT_EXECUTE_FLT4, slc_sf_ellint_RJ)
IMPLEMENT(FLT_EXECUTE_FLT3, slc_sf_ellint_RF)
IMPLEMENT(FLT_EXECUTE_FLT3, slc_sf_ellint_RD)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_ellint_Dcomp)
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_ellint_Pcomp)
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_ellint_F)
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_ellint_E)
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_ellint_D)
IMPLEMENT(FLT_EXECUTE_FLT3, slc_sf_ellint_P)
// Jacobi elliptic functions
IMPLEMENT(FVEC3_EXECUTE_FLT2, slc_sf_elljac)

// Mathieu characteristic values
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_mathieu_a)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_mathieu_b)

// Elementary functions
IMPLEMENT(FLT_EXECUTE_FLT2,      slc_sf_multiply)
IMPLEMENT(FLT_EXECUTE_FLT4,      slc_sf_multiply_err)
IMPLEMENT(FLT_EXECUTE_FLT1_INT1, slc_sf_pow_int)

// Exponential integral functions
IMPLEMENT(FLT_EXECUTE_FLT1,     slc_sf_expint_E1)
IMPLEMENT(FLT_EXECUTE_FLT1,     slc_sf_expint_E2)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_expint_En)
IMPLEMENT(FLT_EXECUTE_FLT1,     slc_sf_expint_E1_scaled)
IMPLEMENT(FLT_EXECUTE_FLT1,     slc_sf_expint_E2_scaled)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_expint_En_scaled)
IMPLEMENT(FLT_EXECUTE_FLT1,     slc_sf_expint_Ei)
IMPLEMENT(FLT_EXECUTE_FLT1,     slc_sf_expint_Ei_scaled)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_Shi)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_Chi)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_expint_3)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_Si)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_Ci)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_atanint)

// Fermi-Dirac functions
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_fermi_dirac_m1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_fermi_dirac_0)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_fermi_dirac_1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_fermi_dirac_2)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_fermi_dirac_mhalf)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_fermi_dirac_half)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_fermi_dirac_3half)
IMPLEMENT(FLT_EXECUTE_INT1_FLT1, slc_sf_fermi_dirac_int)
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_fermi_dirac_inc_0)

// Coulomb functions
IMPLEMENT(FLT_EXECUTE_FLT2, slc_sf_hydrogenicR_1)

// Hypergeometric functions
IMPLEMENT(FLT_EXECUTE_FLT2,      slc_sf_hyperg_0F1)
IMPLEMENT(FLT_EXECUTE_INT2_FLT1, slc_sf_hyperg_1F1_int)
IMPLEMENT(FLT_EXECUTE_INT2_FLT1, slc_sf_hyperg_U_int)
IMPLEMENT(FLT_EXECUTE_FLT3,      slc_sf_hyperg_1F1)
IMPLEMENT(FLT_EXECUTE_FLT3,      slc_sf_hyperg_U)
IMPLEMENT(FLT_EXECUTE_FLT3,      slc_sf_hyperg_2F0)
IMPLEMENT(FLT_EXECUTE_FLT4,      slc_sf_hyperg_2F1)
IMPLEMENT(FLT_EXECUTE_FLT4,      slc_sf_hyperg_2F1_conj)
IMPLEMENT(FLT_EXECUTE_FLT4,      slc_sf_hyperg_2F1_renorm)
IMPLEMENT(FLT_EXECUTE_FLT4,      slc_sf_hyperg_2F1_conj_renorm)



// Main entry point
void Execute(uint x) {
	uint func_id = SETTINGS_FUNC();
	switch(func_id) {
		// Trigonometric special functions
		case FUNC_ID_SF_SIN:                    slc_sf_sin_main(x);                    break;
		case FUNC_ID_SF_COS:                    slc_sf_cos_main(x);                    break;
		case FUNC_ID_SF_SINC:                   slc_sf_sinc_main(x);                   break;
		case FUNC_ID_SF_LNSINH:                 slc_sf_lnsinh_main(x);                 break;
		case FUNC_ID_SF_LNCOSH:                 slc_sf_lncosh_main(x);                 break;
		case FUNC_ID_SF_ANGLE_RESTRICT_SYMM:    slc_sf_angle_restrict_symm_main(x);    break;
		case FUNC_ID_SF_ANGLE_RESTRICT_POS:     slc_sf_angle_restrict_pos_main(x);     break;
		case FUNC_ID_SF_POLAR_TO_RECT:          slc_sf_polar_to_rect_main(x);          break;
		case FUNC_ID_SF_RECT_TO_POLAR:          slc_sf_rect_to_polar_main(x);          break;
		case FUNC_ID_SF_COMPLEX_SIN:            slc_sf_complex_sin_main(x);            break;
		case FUNC_ID_SF_COMPLEX_COS:            slc_sf_complex_cos_main(x);            break;
		case FUNC_ID_SF_COMPLEX_LOGSIN:         slc_sf_complex_logsin_main(x);         break;

		// Exact sin/cos at multiples of π
		case FUNC_ID_SF_SIN_PI:                 slc_sf_sin_pi_main(x);                 break;
		case FUNC_ID_SF_COS_PI:                 slc_sf_cos_pi_main(x);                 break;

		// Dawson integral
		case FUNC_ID_SF_DAWSON:                 slc_sf_dawson_main(x);                 break;

		// Clausen integral
		case FUNC_ID_SF_CLAUSEN:                slc_sf_clausen_main(x);                break;

		// Dilogarithm
		case FUNC_ID_SF_DILOG:                  slc_sf_dilog_main(x);                  break;
		case FUNC_ID_SF_COMPLEX_DILOG:          slc_sf_complex_dilog_main(x);          break;

		// Lambert W functions
		case FUNC_ID_SF_LAMBERT_W0:             slc_sf_lambert_W0_main(x);             break;
		case FUNC_ID_SF_LAMBERT_WM1:            slc_sf_lambert_Wm1_main(x);            break;

		// Synchrotron functions
		case FUNC_ID_SF_SYNCHROTRON_1:          slc_sf_synchrotron_1_main(x);          break;
		case FUNC_ID_SF_SYNCHROTRON_2:          slc_sf_synchrotron_2_main(x);          break;

		// Airy functions
		case FUNC_ID_SF_AIRY_AI:                slc_sf_airy_Ai_main(x);                break;
		case FUNC_ID_SF_AIRY_BI:                slc_sf_airy_Bi_main(x);                break;
		case FUNC_ID_SF_AIRY_AI_DERIV:          slc_sf_airy_Ai_deriv_main(x);          break;
		case FUNC_ID_SF_AIRY_BI_DERIV:          slc_sf_airy_Bi_deriv_main(x);          break;
		case FUNC_ID_SF_AIRY_AI_SCALED:         slc_sf_airy_Ai_scaled_main(x);         break;
		case FUNC_ID_SF_AIRY_BI_SCALED:         slc_sf_airy_Bi_scaled_main(x);         break;
		case FUNC_ID_SF_AIRY_AI_DERIV_SCALED:   slc_sf_airy_Ai_deriv_scaled_main(x);   break;
		case FUNC_ID_SF_AIRY_BI_DERIV_SCALED:   slc_sf_airy_Bi_deriv_scaled_main(x);   break;
		case FUNC_ID_SF_AIRY_ZERO_AI:           slc_sf_airy_zero_Ai_main(x);           break;
		case FUNC_ID_SF_AIRY_ZERO_BI:           slc_sf_airy_zero_Bi_main(x);           break;

		// Exponential special functions
		case FUNC_ID_SF_EXP:                    slc_sf_exp_main(x);                    break;
		case FUNC_ID_SF_EXP_MULT:               slc_sf_exp_mult_main(x);               break;
		case FUNC_ID_SF_EXPM1:                  slc_sf_expm1_main(x);                  break;
		case FUNC_ID_SF_EXPREL:                 slc_sf_exprel_main(x);                 break;
		case FUNC_ID_SF_EXPREL_2:               slc_sf_exprel_2_main(x);               break;
		case FUNC_ID_SF_EXPREL_N:               slc_sf_exprel_n_main(x);               break;

		// Logarithm special functions
		case FUNC_ID_SF_LOG:                    slc_sf_log_main(x);                    break;
		case FUNC_ID_SF_LOG_ABS:                slc_sf_log_abs_main(x);                break;
		case FUNC_ID_SF_LOG_1PLUSX:             slc_sf_log_1plusx_main(x);             break;
		case FUNC_ID_SF_LOG_1PLUSX_MX:          slc_sf_log_1plusx_mx_main(x);          break;
		case FUNC_ID_SF_COMPLEX_LOG:            slc_sf_complex_log_main(x);            break;

		// Error functions
		case FUNC_ID_SF_ERFC:                   slc_sf_erfc_main(x);                   break;
		case FUNC_ID_SF_LOG_ERFC:               slc_sf_log_erfc_main(x);               break;
		case FUNC_ID_SF_ERF:                    slc_sf_erf_main(x);                    break;
		case FUNC_ID_SF_ERF_Z:                  slc_sf_erf_Z_main(x);                  break;
		case FUNC_ID_SF_ERF_Q:                  slc_sf_erf_Q_main(x);                  break;
		case FUNC_ID_SF_HAZARD:                 slc_sf_hazard_main(x);                 break;

		// Bessel functions
		case FUNC_ID_SF_BESSEL_J0:              slc_sf_bessel_J0_main(x);              break;
		case FUNC_ID_SF_BESSEL_J1:              slc_sf_bessel_J1_main(x);              break;
		case FUNC_ID_SF_BESSEL_Y0:              slc_sf_bessel_Y0_main(x);              break;
		case FUNC_ID_SF_BESSEL_Y1:              slc_sf_bessel_Y1_main(x);              break;
		case FUNC_ID_SF_BESSEL_I0:              slc_sf_bessel_I0_main(x);              break;
		case FUNC_ID_SF_BESSEL_I1:              slc_sf_bessel_I1_main(x);              break;
		case FUNC_ID_SF_BESSEL_K0:              slc_sf_bessel_K0_main(x);              break;
		case FUNC_ID_SF_BESSEL_K1:              slc_sf_bessel_K1_main(x);              break;
		case FUNC_ID_SF_BESSEL_I0_SCALED:       slc_sf_bessel_I0_scaled_main(x);       break;
		case FUNC_ID_SF_BESSEL_I1_SCALED:       slc_sf_bessel_I1_scaled_main(x);       break;
		case FUNC_ID_SF_BESSEL_K0_SCALED:       slc_sf_bessel_K0_scaled_main(x);       break;
		case FUNC_ID_SF_BESSEL_K1_SCALED:       slc_sf_bessel_K1_scaled_main(x);       break;
		case FUNC_ID_SF_BESSEL_j0:              slc_sf_bessel_j0_main(x);              break;
		case FUNC_ID_SF_BESSEL_j1:              slc_sf_bessel_j1_main(x);              break;
		case FUNC_ID_SF_BESSEL_y0:              slc_sf_bessel_y0_main(x);              break;
		case FUNC_ID_SF_BESSEL_y1:              slc_sf_bessel_y1_main(x);              break;
		case FUNC_ID_SF_BESSEL_ZERO_J0:         slc_sf_bessel_zero_J0_main(x);         break;
		case FUNC_ID_SF_BESSEL_ZERO_J1:         slc_sf_bessel_zero_J1_main(x);         break;
		case FUNC_ID_SF_BESSEL_JN:              slc_sf_bessel_Jn_main(x);              break;
		case FUNC_ID_SF_BESSEL_YN:              slc_sf_bessel_Yn_main(x);              break;
		case FUNC_ID_SF_BESSEL_IN:              slc_sf_bessel_In_main(x);              break;
		case FUNC_ID_SF_BESSEL_KN:              slc_sf_bessel_Kn_main(x);              break;
		case FUNC_ID_SF_BESSEL_IN_SCALED:       slc_sf_bessel_In_scaled_main(x);       break;
		case FUNC_ID_SF_BESSEL_jl:              slc_sf_bessel_jl_main(x);              break;
		case FUNC_ID_SF_BESSEL_yl:              slc_sf_bessel_yl_main(x);              break;
		case FUNC_ID_SF_BESSEL_il_SCALED:       slc_sf_bessel_il_scaled_main(x);       break;
		case FUNC_ID_SF_BESSEL_kl_SCALED:       slc_sf_bessel_kl_scaled_main(x);       break;

		// Transport functions
		case FUNC_ID_SF_TRANSPORT_2:            slc_sf_transport_2_main(x);            break;
		case FUNC_ID_SF_TRANSPORT_3:            slc_sf_transport_3_main(x);            break;
		case FUNC_ID_SF_TRANSPORT_4:            slc_sf_transport_4_main(x);            break;
		case FUNC_ID_SF_TRANSPORT_5:            slc_sf_transport_5_main(x);            break;

		// Debye functions
		case FUNC_ID_SF_DEBYE_1:                slc_sf_debye_1_main(x);                break;
		case FUNC_ID_SF_DEBYE_2:                slc_sf_debye_2_main(x);                break;
		case FUNC_ID_SF_DEBYE_3:                slc_sf_debye_3_main(x);                break;
		case FUNC_ID_SF_DEBYE_4:                slc_sf_debye_4_main(x);                break;
		case FUNC_ID_SF_DEBYE_5:                slc_sf_debye_5_main(x);                break;
		case FUNC_ID_SF_DEBYE_6:                slc_sf_debye_6_main(x);                break;

		// Gamma functions
		case FUNC_ID_SF_LNGAMMA:                slc_sf_lngamma_main(x);                break;
		case FUNC_ID_SF_GAMMA:                  slc_sf_gamma_main(x);                  break;
		case FUNC_ID_SF_GAMMASTAR:              slc_sf_gammastar_main(x);              break;
		case FUNC_ID_SF_GAMMAINV:               slc_sf_gammainv_main(x);               break;
		case FUNC_ID_SF_FACT:                   slc_sf_fact_main(x);                   break;
		case FUNC_ID_SF_DOUBLEFACT:             slc_sf_doublefact_main(x);             break;
		case FUNC_ID_SF_LNFACT:                 slc_sf_lnfact_main(x);                 break;
		case FUNC_ID_SF_LNDOUBLEFACT:           slc_sf_lndoublefact_main(x);           break;
		case FUNC_ID_SF_LNCHOOSE:               slc_sf_lnchoose_main(x);               break;
		case FUNC_ID_SF_CHOOSE:                 slc_sf_choose_main(x);                 break;
		case FUNC_ID_SF_LNBETA:                 slc_sf_lnbeta_main(x);                 break;
		case FUNC_ID_SF_BETA:                   slc_sf_beta_main(x);                   break;
		case FUNC_ID_SF_LNPOCH:                 slc_sf_lnpoch_main(x);                 break;
		case FUNC_ID_SF_POCH:                   slc_sf_poch_main(x);                   break;
		case FUNC_ID_SF_POCHREL:                slc_sf_pochrel_main(x);                break;
		case FUNC_ID_SF_GAMMA_INC:              slc_sf_gamma_inc_main(x);              break;
		case FUNC_ID_SF_GAMMA_INC_Q:            slc_sf_gamma_inc_Q_main(x);            break;
		case FUNC_ID_SF_GAMMA_INC_P:            slc_sf_gamma_inc_P_main(x);            break;
		case FUNC_ID_SF_LNGAMMA_SGN:            slc_sf_lngamma_sgn_main(x);            break;
		case FUNC_ID_SF_LNGAMMA_COMPLEX:        slc_sf_lngamma_complex_main(x);        break;

		// Psi / Polygamma functions
		case FUNC_ID_SF_PSI:                    slc_sf_psi_main(x);                    break;
		case FUNC_ID_SF_PSI_1:                  slc_sf_psi_1_main(x);                  break;
		case FUNC_ID_SF_PSI_1PIY:               slc_sf_psi_1piy_main(x);               break;
		case FUNC_ID_SF_PSI_INT:                slc_sf_psi_int_main(x);                break;
		case FUNC_ID_SF_PSI_1_INT:              slc_sf_psi_1_int_main(x);              break;

		// Eta / Zeta functions
		case FUNC_ID_SF_ZETA:                   slc_sf_zeta_main(x);                   break;
		case FUNC_ID_SF_ZETAM1:                 slc_sf_zetam1_main(x);                 break;
		case FUNC_ID_SF_ETA:                    slc_sf_eta_main(x);                    break;
		case FUNC_ID_SF_ETA_INT:                slc_sf_eta_int_main(x);                break;
		case FUNC_ID_SF_ZETA_INT:               slc_sf_zeta_int_main(x);               break;
		case FUNC_ID_SF_ZETAM1_INT:             slc_sf_zetam1_int_main(x);             break;
		case FUNC_ID_SF_HZETA:                  slc_sf_hzeta_main(x);                  break;

		// Hermite polynomials
		case FUNC_ID_SF_HERMITE:                slc_sf_hermite_main(x);                break;
		case FUNC_ID_SF_HERMITE_PROB:           slc_sf_hermite_prob_main(x);           break;

		// Legendre polynomials
		case FUNC_ID_SF_LEGENDRE_P1:            slc_sf_legendre_P1_main(x);            break;
		case FUNC_ID_SF_LEGENDRE_P2:            slc_sf_legendre_P2_main(x);            break;
		case FUNC_ID_SF_LEGENDRE_P3:            slc_sf_legendre_P3_main(x);            break;
		case FUNC_ID_SF_LEGENDRE_Q0:            slc_sf_legendre_Q0_main(x);            break;
		case FUNC_ID_SF_LEGENDRE_Q1:            slc_sf_legendre_Q1_main(x);            break;
		case FUNC_ID_SF_LEGENDRE_PL:            slc_sf_legendre_Pl_main(x);            break;
		case FUNC_ID_SF_LEGENDRE_QL:            slc_sf_legendre_Ql_main(x);            break;

		// Gegenbauer polynomials
		case FUNC_ID_SF_GEGENPOLY_1:            slc_sf_gegenpoly_1_main(x);            break;
		case FUNC_ID_SF_GEGENPOLY_2:            slc_sf_gegenpoly_2_main(x);            break;
		case FUNC_ID_SF_GEGENPOLY_3:            slc_sf_gegenpoly_3_main(x);            break;

		// Laguerre polynomials
		case FUNC_ID_SF_LAGUERRE_1:             slc_sf_laguerre_1_main(x);             break;
		case FUNC_ID_SF_LAGUERRE_2:             slc_sf_laguerre_2_main(x);             break;
		case FUNC_ID_SF_LAGUERRE_3:             slc_sf_laguerre_3_main(x);             break;

		// Elliptic integrals
		case FUNC_ID_SF_ELLINT_KCOMP:           slc_sf_ellint_Kcomp_main(x);           break;
		case FUNC_ID_SF_ELLINT_ECOMP:           slc_sf_ellint_Ecomp_main(x);           break;
		case FUNC_ID_SF_ELLINT_RC:              slc_sf_ellint_RC_main(x);              break;
		case FUNC_ID_SF_ELLINT_RJ:              slc_sf_ellint_RJ_main(x);              break;
		case FUNC_ID_SF_ELLINT_RF:              slc_sf_ellint_RF_main(x);              break;
		case FUNC_ID_SF_ELLINT_RD:              slc_sf_ellint_RD_main(x);              break;
		case FUNC_ID_SF_ELLINT_DCOMP:           slc_sf_ellint_Dcomp_main(x);           break;
		case FUNC_ID_SF_ELLINT_PCOMP:           slc_sf_ellint_Pcomp_main(x);           break;
		case FUNC_ID_SF_ELLINT_F:               slc_sf_ellint_F_main(x);               break;
		case FUNC_ID_SF_ELLINT_E:               slc_sf_ellint_E_main(x);               break;
		case FUNC_ID_SF_ELLINT_D:               slc_sf_ellint_D_main(x);               break;
		case FUNC_ID_SF_ELLINT_P:               slc_sf_ellint_P_main(x);               break;

		// Jacobi elliptic functions
		case FUNC_ID_SF_ELLJAC:                 slc_sf_elljac_main(x);                 break;

		// Mathieu characteristic values
		case FUNC_ID_SF_MATHIEU_A:              slc_sf_mathieu_a_main(x);              break;
		case FUNC_ID_SF_MATHIEU_B:              slc_sf_mathieu_b_main(x);              break;

		// Elementary functions
		case FUNC_ID_SF_MULTIPLY:               slc_sf_multiply_main(x);               break;
		case FUNC_ID_SF_MULTIPLY_ERR:           slc_sf_multiply_err_main(x);           break;
		case FUNC_ID_SF_POW_INT:                slc_sf_pow_int_main(x);                break;

		// Exponential integral functions
		case FUNC_ID_SF_EXPINT_E1:              slc_sf_expint_E1_main(x);              break;
		case FUNC_ID_SF_EXPINT_E2:              slc_sf_expint_E2_main(x);              break;
		case FUNC_ID_SF_EXPINT_EN:              slc_sf_expint_En_main(x);              break;
		case FUNC_ID_SF_EXPINT_E1_SCALED:       slc_sf_expint_E1_scaled_main(x);       break;
		case FUNC_ID_SF_EXPINT_E2_SCALED:       slc_sf_expint_E2_scaled_main(x);       break;
		case FUNC_ID_SF_EXPINT_EN_SCALED:       slc_sf_expint_En_scaled_main(x);       break;
		case FUNC_ID_SF_EXPINT_EI:              slc_sf_expint_Ei_main(x);              break;
		case FUNC_ID_SF_EXPINT_EI_SCALED:       slc_sf_expint_Ei_scaled_main(x);       break;
		case FUNC_ID_SF_SHI:                    slc_sf_Shi_main(x);                    break;
		case FUNC_ID_SF_CHI:                    slc_sf_Chi_main(x);                    break;
		case FUNC_ID_SF_EXPINT_3:               slc_sf_expint_3_main(x);               break;
		case FUNC_ID_SF_SI:                     slc_sf_Si_main(x);                     break;
		case FUNC_ID_SF_CI:                     slc_sf_Ci_main(x);                     break;
		case FUNC_ID_SF_ATANINT:                slc_sf_atanint_main(x);                break;

		// Fermi-Dirac functions
		case FUNC_ID_SF_FERMI_DIRAC_M1:         slc_sf_fermi_dirac_m1_main(x);         break;
		case FUNC_ID_SF_FERMI_DIRAC_0:          slc_sf_fermi_dirac_0_main(x);          break;
		case FUNC_ID_SF_FERMI_DIRAC_1:          slc_sf_fermi_dirac_1_main(x);          break;
		case FUNC_ID_SF_FERMI_DIRAC_2:          slc_sf_fermi_dirac_2_main(x);          break;
		case FUNC_ID_SF_FERMI_DIRAC_MHALF:      slc_sf_fermi_dirac_mhalf_main(x);      break;
		case FUNC_ID_SF_FERMI_DIRAC_HALF:       slc_sf_fermi_dirac_half_main(x);       break;
		case FUNC_ID_SF_FERMI_DIRAC_3HALF:      slc_sf_fermi_dirac_3half_main(x);      break;
		case FUNC_ID_SF_FERMI_DIRAC_INT:        slc_sf_fermi_dirac_int_main(x);        break;
		case FUNC_ID_SF_FERMI_DIRAC_INC_0:      slc_sf_fermi_dirac_inc_0_main(x);      break;

		// Coulomb functions
		case FUNC_ID_SF_HYDROGENICR_1:          slc_sf_hydrogenicR_1_main(x);          break;

		// Hypergeometric functions
		case FUNC_ID_SF_HYPERG_0F1:             slc_sf_hyperg_0F1_main(x);             break;
		case FUNC_ID_SF_HYPERG_1F1_INT:         slc_sf_hyperg_1F1_int_main(x);         break;
		case FUNC_ID_SF_HYPERG_U_INT:           slc_sf_hyperg_U_int_main(x);           break;
		case FUNC_ID_SF_HYPERG_1F1:             slc_sf_hyperg_1F1_main(x);             break;
		case FUNC_ID_SF_HYPERG_U:               slc_sf_hyperg_U_main(x);               break;
		case FUNC_ID_SF_HYPERG_2F0:             slc_sf_hyperg_2F0_main(x);             break;
		case FUNC_ID_SF_HYPERG_2F1:             slc_sf_hyperg_2F1_main(x);             break;
		case FUNC_ID_SF_HYPERG_2F1_CONJ:        slc_sf_hyperg_2F1_conj_main(x);        break;
		case FUNC_ID_SF_HYPERG_2F1_RENORM:      slc_sf_hyperg_2F1_renorm_main(x);      break;
		case FUNC_ID_SF_HYPERG_2F1_CONJ_RENORM: slc_sf_hyperg_2F1_conj_renorm_main(x); break;

		default: break;
	}
}




#endif
