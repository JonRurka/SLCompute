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

// Exponential special functions (gsl_sf_exp)
#define FUNC_ID_SF_EXP                      8
#define FUNC_ID_SF_EXPM1                    9
#define FUNC_ID_SF_EXPREL                   10
#define FUNC_ID_SF_EXPREL_2                 11

// Logarithm special functions (gsl_sf_log)
#define FUNC_ID_SF_LOG                      12
#define FUNC_ID_SF_LOG_ABS                  13
#define FUNC_ID_SF_LOG_1PLUSX               14
#define FUNC_ID_SF_LOG_1PLUSX_MX            15

// Error functions (gsl_sf_erf)
#define FUNC_ID_SF_ERFC                     16
#define FUNC_ID_SF_LOG_ERFC                 17
#define FUNC_ID_SF_ERF                      18
#define FUNC_ID_SF_ERF_Z                    19
#define FUNC_ID_SF_ERF_Q                    20
#define FUNC_ID_SF_HAZARD                   21




// Combinations of result buffers, and parameter type presets

#define FLT_EXECUTE_FLT1(func, idx)\
    write_res_float(idx,        \
        func(                   \
            true,               \
            Get_Float(1, idx)   \
            )                   \
        );

#define FLT_EXECUTE_CPX1(func, idx)\
    write_res_float(idx,        \
        func(                   \
            Get_Complex(1, idx) \
            )                   \
        );




// Function implementations

// Trigonometric special functions
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_sin)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_cos)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_sinc)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_lnsinh)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_lncosh)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_angle_restrict_symm)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_angle_restrict_pos)

// Exponential special functions
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_exp)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_expm1)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_exprel)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_exprel_2)

// Logarithm special functions
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_log)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_log_abs)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_log_1plusx)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_log_1plusx_mx)

// Error functions
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_erfc)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_log_erfc)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_erf)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_erf_Z)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_erf_Q)
IMPLEMENT(FLT_EXECUTE_FLT1, slc_sf_hazard)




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

		// Exponential special functions
		case FUNC_ID_SF_EXP:                    slc_sf_exp_main(x);                    break;
		case FUNC_ID_SF_EXPM1:                  slc_sf_expm1_main(x);                  break;
		case FUNC_ID_SF_EXPREL:                 slc_sf_exprel_main(x);                 break;
		case FUNC_ID_SF_EXPREL_2:               slc_sf_exprel_2_main(x);               break;

		// Logarithm special functions
		case FUNC_ID_SF_LOG:                    slc_sf_log_main(x);                    break;
		case FUNC_ID_SF_LOG_ABS:                slc_sf_log_abs_main(x);                break;
		case FUNC_ID_SF_LOG_1PLUSX:             slc_sf_log_1plusx_main(x);             break;
		case FUNC_ID_SF_LOG_1PLUSX_MX:          slc_sf_log_1plusx_mx_main(x);          break;

		// Error functions
		case FUNC_ID_SF_ERFC:                   slc_sf_erfc_main(x);                   break;
		case FUNC_ID_SF_LOG_ERFC:               slc_sf_log_erfc_main(x);               break;
		case FUNC_ID_SF_ERF:                    slc_sf_erf_main(x);                    break;
		case FUNC_ID_SF_ERF_Z:                  slc_sf_erf_Z_main(x);                  break;
		case FUNC_ID_SF_ERF_Q:                  slc_sf_erf_Q_main(x);                  break;
		case FUNC_ID_SF_HAZARD:                 slc_sf_hazard_main(x);                 break;

		default: break;
	}
}




#endif
