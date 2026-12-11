#ifndef _USL_INC_
#define _USL_INC_

#include "Types.inc"
#include "Buffers.inc"
#include "compat.inc"




#if USL_VULKAN == 1

#elif USL_OPENCL == 1

#elif USL_DIRECTX_UNITY3D == 1

#endif

// Bridge USL platform macros to SLC language macros so libSLC files
// see the correct language when included after USL.inc.
#if USL_VULKAN == 1
#define GLSL
#elif USL_DIRECTX_UNITY3D == 1
#define HLSL
#elif USL_OPENCL == 1
#define OPENCL
#elif USL_CUDA == 1
#define CUDA
#endif


#endif // _USL_INC_