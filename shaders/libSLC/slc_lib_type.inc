#ifndef _SLC_LIB_TYPE_H_
#define _SLC_LIB_TYPE_H_

#ifndef STRUCT
#define STRUCT
#endif

#ifndef DEVICE_FUNC
#define DEVICE_FUNC
#endif

#ifndef TRUE
#define TRUE 1
#endif

#ifndef FALSE
#define FALSE 0
#endif

#ifdef CUDA

// slc_result must be a C++ struct so that slc_result(val, err) calls a constructor;
// GLSL vec2/dvec2 constructors are not available in CUDA device code.
#ifdef SLC_DOUBLE
#define slc_type double
struct slc_result {
    double x, y;
    __device__ __host__ slc_result() = default;
    __device__ __host__ slc_result(double v, double e) : x(v), y(e) {}
};
#else
#define slc_type float
#define SLC_FLOAT
struct slc_result {
    float x, y;
    __device__ __host__ slc_result() = default;
    __device__ __host__ slc_result(float v, float e) : x(v), y(e) {}
};
#endif
#define FOUND_TYPE

#elif defined(OPENCL)

// OpenCL C: slc_result is a native vector type; use SLC_RESULT() to construct
#ifdef SLC_DOUBLE
#define slc_type double
#define slc_result double2
#else
#define slc_type float
#define SLC_FLOAT
#define slc_result float2
#endif
#define FOUND_TYPE

#elif defined(HLSL)

// HLSL uses float2/double2 vector types, same names as OpenCL/CUDA
#ifdef SLC_DOUBLE
#define slc_type double
#define slc_result double2
#else
#define slc_type float
#define SLC_FLOAT
#define slc_result float2
#endif
#define FOUND_TYPE

#else // GLSL

#ifdef SLC_FLOAT
//typedef float slc_type;
#define slc_type float
#define slc_result vec2
#define FOUND_TYPE
#endif

#ifdef  SLC_DOUBLE
//typedef double slc_type;
#define slc_type double
#define slc_result dvec2
#define FOUND_TYPE
#endif

#ifndef FOUND_TYPE
//typedef float slc_type;
#define slc_type float
#define slc_result vec2
#define SLC_FLOAT
#endif

#endif // CUDA / OPENCL / HLSL

/* Integer types — independent of float/double precision selection */
#define slc_int_type  int
#define slc_uint_type uint

/* Precision-generic vector types */
#if defined(CUDA) || defined(OPENCL) || defined(HLSL)
#ifdef SLC_DOUBLE
#define slc_vec2_type double2
#define slc_vec3_type double3
#define slc_vec4_type double4
#else
#define slc_vec2_type float2
#define slc_vec3_type float3
#define slc_vec4_type float4
#endif
#else // GLSL
#ifdef SLC_DOUBLE
#define slc_vec2_type dvec2
#define slc_vec3_type dvec3
#define slc_vec4_type dvec4
#else
#define slc_vec2_type vec2
#define slc_vec3_type vec3
#define slc_vec4_type vec4
#endif
#endif // CUDA || OPENCL || HLSL

/* Vector result types: val + err pair, parallel to slc_result for scalars */
struct slc_vec2_result { slc_vec2_type val; slc_vec2_type err; };
struct slc_vec3_result { slc_vec3_type val; slc_vec3_type err; };
struct slc_vec4_result { slc_vec4_type val; slc_vec4_type err; };

/* slc_result: val/err pair returned by helper functions.
 * .x = value, .y = absolute error estimate.
 * Construct with slc_result(val, err); access with .x / .y. */

#ifdef HLSL
#define SLC_TYPE(x) slc_type(x)
#define SLC_CAST(t, x) t(x)
#define FOUND_LANG
#endif

#ifdef GLSL
#define SLC_TYPE(x) slc_type(x)
#define SLC_CAST(t, x) t(x)
#define FOUND_LANG
#endif

#ifdef CUDA
#define SLC_TYPE(x) slc_type(x)
#define SLC_CAST(t, x) (t)(x)
#define FOUND_LANG
#endif

#ifdef OPENCL
#define SLC_TYPE(x) (slc_type)(x)
#define SLC_CAST(t, x) (t)(x)
#define FOUND_LANG
#endif

/* SLC_RESULT(val, err) — platform-safe slc_result constructor.
 * OpenCL C uses vector-literal syntax; all other platforms use constructor syntax. */
#ifdef OPENCL
#define SLC_RESULT(v, e) (slc_result)((v), (e))
#else
#define SLC_RESULT(v, e) slc_result((v), (e))
#endif

// Complex data type
#define COMPLEX_TYPE_STRIDE 2
struct slc_complex
{
	slc_type dat[2];
};
#define SLC_REAL(z) ((z).dat[0])
#define SLC_IMAG(z) ((z).dat[1])
#define SLC_REAL_INT(z) (ROUNT_TO_INT((z).dat[0]))
#define SLC_IMAG_INT(z) (ROUNT_TO_INT((z).dat[1]))
#define SLC_COMPLEX_P(zp) ((zp)->dat)
#define SLC_COMPLEX_P_REAL(zp) ((zp).dat[0])
#define SLC_COMPLEX_P_IMAG(zp) ((zp).dat[1])

// TODO: should probably use slc_fcmp
#define SLC_COMPLEX_EQ(z1,z2) (((z1).dat[0] == (z2).dat[0]) && ((z1).dat[1] == (z2).dat[1]))

#define SLC_SET_COMPLEX(zp,x,y)  do {(zp).dat[0]=(x); (zp).dat[1]=(y);} while(false)
#define SLC_SET_REAL(zp,x)       do {(zp)->dat[0]=(x);} while(false)
#define SLC_SET_IMAG(zp,y)       do {(zp)->dat[1]=(y);} while(false)

/* Complex numbers */

DEVICE_FUNC STRUCT slc_complex slc_complex_polar (slc_type r, slc_type theta) /* r= r e^(i theta) */
{
	slc_complex z;
	SLC_SET_COMPLEX (z, r * cos (theta), r * sin (theta));
	return z;
}

DEVICE_FUNC STRUCT slc_complex slc_complex_rect (slc_type x, slc_type y)  /* r= real+i*imag */
{
	/* return z = x + i y */
	slc_complex z;
	SLC_SET_COMPLEX (z, x, y);
	return z;
}

#define SLC_COMPLEX_ONE (slc_complex_rect(1.0,0.0))
#define SLC_COMPLEX_ZERO (slc_complex_rect(0.0,0.0))
#define SLC_COMPLEX_NEGONE (slc_complex_rect(-1.0,0.0))


#ifndef FOUND_LANG
You need to define HLSL, GLSL, CUDA, or OPENCL
#endif

#endif // __SLC_LIB_TYPE_H__