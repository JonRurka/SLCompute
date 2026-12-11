#ifndef _COMPAT_INC_
#define _COMPAT_INC_

#include "Types.inc"

//
// Compatibility functions
//

// https://stackoverflow.com/questions/7610631/glsl-mod-vs-hlsl-fmod
#define FMOD(x, y) (x - y * floor(x/y))


#if USL_OPENCL == 1 || USL_CUDA == 1
#define FABS(val) fabs(val)
#else
#define FABS(val) abs(val)
#endif


#define SQR_MAG(val) dot(val, val)

DEVICE_FUNC float sqrMagnitude(fvec3 val) 
{
	return val.x * val.x + val.y * val.y + val.z * val.z;
	//return dot(val, val);
}

#define VECTOR_ANGLE(out_val, from, to) 				\
    float num = sqrt(SQR_MAG(from) * SQR_MAG(to)); 		\
    if (num < 0.0000000000000001) 						\
    { 													\
        out_val = 0; 									\
    } 													\
	else { 												\
		float num2 = clamp(dot(from, to) / num, -1, 1); \
		out_val = acos(num2) * 57.29578; 				\
	}

DEVICE_FUNC float vector_angle(fvec3 from, fvec3 to){
    float num = sqrt(SQR_MAG(from) * SQR_MAG(to));
    if (num < 0.0000000000000001)
    {
        return 0;
    }
    float num2 = clamp(dot(from, to) / num, -1, 1);
    return acos(num2) * 57.29578;
}

#define TRIANGLE_NORMAL(v1, v2, v3) normalize(cross(v2 - v1, v3 - v1))

#define EQUALS_3D(v1, v2) (v1.x == v2.x && v1.y == v2.y && v1.z == v2.z)

// CUDA lacks dot/cross/normalize/clamp as vector builtins — provide them here
// so the shared macros above (SQR_MAG, VECTOR_ANGLE, TRIANGLE_NORMAL) compile unchanged.
#if USL_CUDA == 1

__device__ __forceinline__ float  dot(float2 a,  float2 b)  { return a.x*b.x + a.y*b.y; }
__device__ __forceinline__ float  dot(float3 a,  float3 b)  { return a.x*b.x + a.y*b.y + a.z*b.z; }
__device__ __forceinline__ float  dot(float4 a,  float4 b)  { return a.x*b.x + a.y*b.y + a.z*b.z + a.w*b.w; }
__device__ __forceinline__ double dot(double2 a, double2 b) { return a.x*b.x + a.y*b.y; }
__device__ __forceinline__ double dot(double3 a, double3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
__device__ __forceinline__ double dot(double4 a, double4 b) { return a.x*b.x + a.y*b.y + a.z*b.z + a.w*b.w; }

__device__ __forceinline__ float3 cross(float3 a, float3 b) {
    return make_float3(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x);
}
__device__ __forceinline__ double3 cross(double3 a, double3 b) {
    return make_double3(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x);
}

__device__ __forceinline__ float3 normalize(float3 v) {
    float inv = rsqrtf(v.x*v.x + v.y*v.y + v.z*v.z);
    return make_float3(v.x*inv, v.y*inv, v.z*inv);
}
__device__ __forceinline__ double3 normalize(double3 v) {
    double inv = rsqrt(v.x*v.x + v.y*v.y + v.z*v.z);
    return make_double3(v.x*inv, v.y*inv, v.z*inv);
}

__device__ __forceinline__ float  clamp(float  v, float  lo, float  hi) { return fminf(fmaxf(v, lo), hi); }
__device__ __forceinline__ double clamp(double v, double lo, double hi) { return fmin(fmax(v, lo), hi); }

#endif // USL_CUDA

#if USL_VULKAN == 1

#define LERP(__start__, __end__, __delta__) mix(__start__, __end__, __delta__)

#elif USL_OPENCL == 1

#define LERP(__start__, __end__, __delta__) lerp(__start__, __end__, __delta__)


#elif USL_DIRECTX_UNITY3D == 1

#define LERP(__start__, __end__, __delta__) lerp(__start__, __end__, __delta__)

#elif USL_CUDA == 1

#define LERP(__start__, __end__, __delta__) ((__start__) + (__delta__) * ((__end__) - (__start__)))

#endif



#if USL_CUDA == 1
#define ASUINT(d, lowbits, highbits) \
    do { lowbits = __double2loint(d); highbits = __double2hiint(d); } while(0)
#define ASDOUBLE(lowbits, highbits) __hiloint2double(highbits, lowbits)
#elif USL_OPENCL == 1
#define ASUINT(d, lowbits, highbits) \
    do { uint2 _tmp = as_uint2(d); lowbits = _tmp.s0; highbits = _tmp.s1; } while(0)
#define ASDOUBLE(lowbits, highbits) as_double((uint2)(lowbits, highbits))
#elif USL_VULKAN == 1
#define ASUINT(d, lowbits, highbits) \
    do { uvec2 _tmp = unpackDouble2x32(d); lowbits = _tmp.x; highbits = _tmp.y; } while(0)
#define ASDOUBLE(lowbits, highbits) packDouble2x32(uvec2(lowbits, highbits))
#else // HLSL / DirectX
#define ASUINT(d, lowbits, highbits) asuint(d, lowbits, highbits)
#define ASDOUBLE(lowbits, highbits) asdouble(lowbits, highbits)
#endif


#endif // _COMPAT_INC_