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




// Combinations of result buffers, and parameter type presets

#define FLT_EXECUTE_FLT1(func, idx)\
    write_res_float(idx,        \
        func(                   \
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

		default: break;
	}
}




#endif
