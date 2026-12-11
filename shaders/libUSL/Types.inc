#ifndef _TYPES_INC_
#define _TYPES_INC_


// OpenCL requires the 'struct' keyword before any variable declaration of a custom struct.
#if USL_OPENCL == 1
#define STRUCT struct
#else
#define STRUCT 
#endif

#if USL_VULKAN == 1

#define fvec2 vec2
#define fvec3 vec3
#define fvec4 vec4

#define ivec2 ivec2
#define ivec3 ivec3
#define ivec4 ivec4

#define uvec2 uvec2
#define uvec3 uvec3
#define uvec4 uvec4

#define fmat4x4 mat4x4
#define fmat3x3 mat3x3

#define INT(val) int(val)

#define UINT(val) uint(val)

#define FLOAT(val) float(val)

#elif USL_CUDA == 1

#define fvec2 float2
#define fvec3 float3
#define fvec4 float4

#define ivec2 int2
#define ivec3 int3
#define ivec4 int4

#define uvec2 uint2
#define uvec3 uint3
#define uvec4 uint4

// CUDA has no built-in matrix types; row-major struct wrappers
struct fmat4x4_t { float4 rows[4]; };
struct fmat3x3_t { float3 rows[3]; };
#define fmat4x4 fmat4x4_t
#define fmat3x3 fmat3x3_t

#define INT(val)   (int)(val)
#define UINT(val)  (unsigned int)(val)
#define FLOAT(val) (float)(val)

#elif USL_OPENCL == 1

#define fvec2 float2
#define fvec3 float3
#define fvec4 float4

#define ivec2 int2
#define ivec3 int3
#define ivec4 int4

#define uvec2 uint2
#define uvec3 uint3
#define uvec4 uint4

// OpenCL C has no built-in matrix types; row-major struct wrappers
typedef struct { float4 rows[4]; } fmat4x4_t;
typedef struct { float3 rows[3]; } fmat3x3_t;
#define fmat4x4 fmat4x4_t
#define fmat3x3 fmat3x3_t

#define INT(val)   (int)(val)
#define UINT(val)  (uint)(val)
#define FLOAT(val) (float)(val)

#else // DirectX / HLSL

#define fvec2 float2
#define fvec3 float3
#define fvec4 float4

#define ivec2 int2
#define ivec3 int3
#define ivec4 int4

#define uvec2 uint2
#define uvec3 uint3
#define uvec4 uint4

#define fmat4x4 float4x4
#define fmat3x3 float3x3

#define INT(val)   (int)(val)
#define UINT(val)  (uint)(val)
#define FLOAT(val) (float)(val)

#endif // platform


#if USL_DIRECTX_UNITY3D == 1 || USL_VULKAN == 1



#define FVEC2(x, y) fvec2(x, y)

#define IVEC2(x, y) ivec2(x, y)

#define UVEC2(x, y) uvec2(x, y)


#define FVEC3(x, y, z) fvec3(x, y, z)

#define IVEC3(x, y, z) ivec3(x, y, z)

#define UVEC3(x, y, z) uvec3(x, y, z)


#define FVEC4(x, y, z, w) fvec4(x, y, z, w)

#define IVEC4(x, y, z, w) ivec4(x, y, z, w)

#define UVEC4(x, y, z, w) uvec4(x, y, z, w)



#elif USL_CUDA == 1

#define FVEC2(x, y) make_float2(x, y)

#define IVEC2(x, y) make_int2(x, y)

#define UVEC2(x, y) make_uint2(x, y)


#define FVEC3(x, y, z) make_float3(x, y, z)

#define IVEC3(x, y, z) make_int3(x, y, z)

#define UVEC3(x, y, z) make_uint3(x, y, z)


#define FVEC4(x, y, z, w) make_float4(x, y, z, w)

#define IVEC4(x, y, z, w) make_int4(x, y, z, w)

#define UVEC4(x, y, z, w) make_uint4(x, y, z, w)

#elif USL_OPENCL == 1

#define FVEC2(x, y) (fvec2)(x, y)

#define IVEC2(x, y) (ivec2)(x, y)

#define UVEC2(x, y) (uvec2)(x, y)


#define FVEC3(x, y, z) (fvec3)(x, y, z)

#define IVEC3(x, y, z) (ivec3)(x, y, z)

#define UVEC3(x, y, z) (uvec3)(x, y, z)


#define FVEC4(x, y, z, w) (fvec4)(x, y, z, w)

#define IVEC4(x, y, z, w) (ivec4)(x, y, z, w)

#define UVEC4(x, y, z, w) (uvec4)(x, y, z, w)

#endif

#define FVEC2_ZERO FVEC2(0, 0)

#define IVEC2_ZERO IVEC2(0, 0)

#define UVEC2_ZERO UVEC2(0, 0)


#define FVEC3_ZERO FVEC3(0, 0, 0)

#define IVEC3_ZERO IVEC3(0, 0, 0)

#define UVEC3_ZERO UVEC3(0, 0, 0)


#define FVEC4_ZERO FVEC4(0, 0, 0, 0)

#define IVEC4_ZERO IVEC4(0, 0, 0, 0)

#define UVEC4_ZERO UVEC4(0, 0, 0, 0)


#if USL_VULKAN == 1

#define CONST_ARRAY const

#elif USL_DIRECTX_UNITY3D == 1

#define CONST_ARRAY static const

#elif USL_CUDA == 1

#define CONST_ARRAY __device__ const

#elif USL_OPENCL == 1

#define CONST_ARRAY __constant

#endif

#if USL_CUDA == 1
#define DEVICE_FUNC __device__ __host__
#else
#define DEVICE_FUNC
#endif


#endif // _TYPES_INC_