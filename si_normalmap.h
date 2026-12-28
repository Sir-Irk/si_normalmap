/* LICENSE AT END OF FILE */

/***************************************************************************
 * Sir Irk's normal map generator
 *
 * Basic use:
 *     #define SI_NORMALMAP_IMPLEMENTATION in one file before including this header to get
 *     the implementation. Otherwise this acts as a regular header file.
 *
 *     uint32_t *in = ...load pixels from image
 *     sinm_options options = sinm_default_options();
 *     options.scale = 2.0f;
 *     options.blurRadius = 4.0f;
 *     uint32_t *nm = sinm_normal_map(in, w, h, &options); // or NULL for the default options
 *     ...write normal map to a file
 *     free(nm);
 *
 * Pixels are 32 bit with red in the lowest byte, then green, blue and alpha.
 *
 * Other defines you can use (before including this file):
 *     #define SI_NORMALMAP_STATIC for static definitions (no extern functions)
 *     #define SINM_USE_SIMD 0 to only use scalar code
 *     #define SINM_MALLOC(size) and SINM_FREE(ptr) to replace malloc and free
 *
 * Changelog:
 *     2.1 Only adds to 2.0. Existing calls give the same output.
 *         Added sinm_blend_normal_maps, which layers two normal maps without flattening them like sinm_composite does.
 *         Added the "kernel" option.
 *         Added sinm_normal_map_float and versions with your own buffer, for 16 bit or float textures.
 *     2.0 Options moved into a struct. Heights are floats, so blurred slopes are smooth instead of stepped.
 *         These old calls fail to compile or link until they are updated:
 *
 *         Old: sinm_normal_map(in, w, h, scale, blurRadius, greyscaleType, flipY)
 *         New: sinm_normal_map(in, w, h, &options)
 *
 *         Old: sinm_normal_map_buffer(in, out, w, h, scale, blurRadius, greyscaleType, flipY)
 *         New: sinm_normal_map_buffer(in, out, w, h, &options)
 *
 *         Old: sinm_composite_alloc(in1, in2, w, h)
 *         New: sinm_composite(in1, in2, w, h)
 *
 *         Old: sinm_composite(in1, in2, out, w, h)
 *         New: sinm_composite_buffer(in1, in2, out, w, h)
 *
 *         Old: sinm_greyscale(in, out, w, h, type)
 *         New: sinm_greyscale_buffer(in, out, w, h, type)
 *
 *         A positive scale now raises bright areas. It used to sink them, so negate "scale" to keep the old look.
 *         sinm_normalize takes a scale of 0, which gives a flat map. A negative scale flips x and y instead of z.
 *         Added sinm_height_map_buffer, sinm_blur_height_map, sinm_normal_map_from_heights_buffer and wrapping edges.
 *     1.x Versions before the changelog. They do not define SINM_VERSION_MAJOR.
 *
 ***************************************************************************/

#ifndef SI_NORMALMAP_H
#define SI_NORMALMAP_H

// A new major version can break existing code. A new minor version only adds to it.
#define SINM_VERSION_MAJOR 2
#define SINM_VERSION_MINOR 1

#include <assert.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef SINM_DEF
#ifdef SI_NORMALMAP_STATIC
#define SINM_DEF static
#else
#define SINM_DEF
#endif
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef enum
{
    sinm_greyscale_none, // The image is already grey. Uses the red channel
    sinm_greyscale_lightness,
    sinm_greyscale_average,
    sinm_greyscale_luminance,
    sinm_greyscale_count, // Used for iterating, not a valid option
} sinm_greyscale_type;

typedef enum
{
    sinm_edge_clamp, // Repeat the border pixels
    sinm_edge_wrap,  // Continue from the opposite side, for tiling textures
} sinm_edge_mode;

typedef enum
{
    sinm_kernel_sobel,   // A bit of smoothing, which hides noise
    sinm_kernel_scharr,  // Follows diagonals and curves more evenly than sobel. Good for fine detail
    sinm_kernel_central, // No smoothing. The sharpest, but noise shows the most, so it suits clean height maps
    sinm_kernel_count,   // Used for iterating, not a valid option
} sinm_kernel_type;

// Always start from sinm_default_options(). A zeroed struct has a "scale" of 0, which gives a flat map.
typedef struct
{
    float scale;                   // Default 1. "Intensifies" the angle. Positive raises bright areas and negative sinks them
    float blurRadius;              // Default 0. Radius for gaussian blurring before generating normals. Below 1 is off
    sinm_greyscale_type greyscale; // Default sinm_greyscale_luminance. Conversion from color to height
    sinm_edge_mode edge;           // Default sinm_edge_clamp. What the blur and the normals see past the border
    int flipY;                     // Default 0, where green points down the image. Non-zero points it up
    sinm_kernel_type kernel;       // Default sinm_kernel_sobel. How slopes are measured. The strength is the same with all of them
} sinm_options;

SINM_DEF sinm_options
sinm_default_options(void);

// Functions ending in _buffer write to a buffer that you pass in. Functions that return a buffer allocate it, and you
// free it with free() or with your own SINM_FREE

SINM_DEF uint32_t *
sinm_normal_map(const uint32_t *in, int32_t w, int32_t h, const sinm_options *options);
// Allocates a new buffer and generates the normal map
// "options" can be NULL for the defaults
// Returns NULL if out of memory, the size is not positive or an option is invalid

SINM_DEF int
sinm_normal_map_buffer(const uint32_t *in, uint32_t *out, int32_t w, int32_t h, const sinm_options *options);
// Same as sinm_normal_map but takes a pre-allocated buffer of w * h pixels for output, which can be the same as "in"
// Returns 1 on success and 0 on failure

SINM_DEF int
sinm_normal_map_from_heights_buffer(const float *heights, uint32_t *out, int32_t w, int32_t h, const sinm_options *options);
// Generates a normal map from heights, such as a 16 bit or float height map. 0 to 1 is the same range as 8 bit
// input, but any finite values work. "heights" is not changed and the greyscale option is not used
// Allocates nothing when "blurRadius" is below 1. Returns 1 on success and 0 if out of memory, the size is not positive
// or the kernel is invalid

SINM_DEF float *
sinm_normal_map_float(const uint32_t *in, int32_t w, int32_t h, const sinm_options *options);
// Same as sinm_normal_map but without rounding to 8 bits, which shows as steps in reflections on smooth surfaces
// Each pixel is 3 floats, x y z, from -1 to 1. To store them as unsigned 16 bit, use (value + 1) * 32767.5 + 0.5

SINM_DEF int
sinm_normal_map_float_buffer(const uint32_t *in, float *out, int32_t w, int32_t h, const sinm_options *options);
// Same as sinm_normal_map_float but takes a pre-allocated buffer of w * h * 3 floats for output
// Returns 1 on success and 0 on failure

SINM_DEF int
sinm_normal_map_from_heights_float_buffer(const float *heights, float *out, int32_t w, int32_t h, const sinm_options *options);
// Same as sinm_normal_map_from_heights_buffer but with the output of sinm_normal_map_float, so nothing is rounded to
// 8 bits on the way. "out" is w * h * 3 floats and cannot overlap "heights"

SINM_DEF void
sinm_height_map_buffer(const uint32_t *in, float *heights, int32_t w, int32_t h, sinm_greyscale_type type);
// Converts an image to heights from 0 to 1. Unlike sinm_greyscale_buffer this does not round to 8 bits

SINM_DEF int
sinm_blur_height_map(float *heights, float *temp, int32_t w, int32_t h, float radius, sinm_edge_mode edge);
// Gaussian blurs "heights" in place. The radius is limited to half of the smaller side, and below 1 does nothing
// "temp" is scratch space for w * h floats. It can be NULL, which allocates and frees it for you
// Returns 1 on success and 0 if out of memory or the size is not positive. "heights" is unchanged on failure

SINM_DEF void
sinm_greyscale_buffer(const uint32_t *in, uint32_t *out, int32_t w, int32_t h, sinm_greyscale_type type);
// Converts values in "in" to greyscale using either the
// lightness, average or luminance methods. sinm_greyscale_none copies the red channel to green and blue
// Result can be produced in-place if "in" and "out" are the same buffers

SINM_DEF void
sinm_normalize(uint32_t *in, int32_t w, int32_t h, float scale, int flipY);
// Normalize the values of "in" to a length of 1
// "scale" is multiplied with x and y before normalizing, so values above 1 "intensify" the angle and 0 flattens it
// "flipY" inverts the green channel when non-zero

SINM_DEF uint32_t *
sinm_blend_normal_maps(const uint32_t *in1, const uint32_t *in2, int32_t w, int32_t h);
// Layers two normal maps, such as fine and broad detail, and keeps the full strength of both. The result is the same as
// adding the heights that the maps came from, and does not need normalizing. Both maps must use the same "flipY"
// Returns the result in a newly allocated buffer, or NULL if out of memory or the size is not positive

SINM_DEF void
sinm_blend_normal_maps_buffer(const uint32_t *in1, const uint32_t *in2, uint32_t *out, int32_t w, int32_t h);
// Same as sinm_blend_normal_maps but uses a pre-allocated buffer for the result, which can be the same as either input

SINM_DEF uint32_t *
sinm_composite(const uint32_t *in1, const uint32_t *in2, int32_t w, int32_t h);
// combine two images by averaging their color values. Returns the result in a newly allocated buffer,
// or NULL if out of memory. This flattens normal maps, so use sinm_blend_normal_maps for those

SINM_DEF void
sinm_composite_buffer(const uint32_t *in1, const uint32_t *in2, uint32_t *out, int32_t w, int32_t h);
// Same as sinm_composite but uses a pre-allocated buffer for the result

#ifdef __cplusplus
}
#endif

#endif // SI_NORMALMAP_H

#if defined(SI_NORMALMAP_IMPLEMENTATION) && !defined(SI_NORMALMAP_IMPLEMENTATION_DONE)
#define SI_NORMALMAP_IMPLEMENTATION_DONE

#if defined(SINM_MALLOC) != defined(SINM_FREE)
#error "Define both SINM_MALLOC and SINM_FREE, or neither"
#endif

#ifndef SINM_MALLOC
#define SINM_MALLOC(size) malloc(size)
#define SINM_FREE(ptr) free(ptr)
#endif

#ifndef _MSC_VER
#ifdef __cplusplus
#define sinm__inline inline
#else
#define sinm__inline
#endif
#else
#define sinm__inline __forceinline
#endif

#ifndef SINM_USE_SIMD
// GCC and Clang do not enable SSE2 by default on 32 bit x86
#if defined(__x86_64__) || defined(_M_X64) || defined(__SSE2__) || defined(_M_IX86)
#define SINM_USE_SIMD 1
#endif
#endif

#if SINM_USE_SIMD
#ifdef _MSC_VER
#include <intrin.h>
#else
#include <x86intrin.h>
#endif
#endif

#ifdef __cplusplus
extern "C" {
#endif

#if SINM_USE_SIMD
// The 8 wide path uses 256 bit integer operations, which need AVX2 and not just AVX.
#ifdef __AVX2__
#define simd_prefix_float(name) _mm256_##name
#define SINM_SIMD_WIDTH 8
#define simd__int __m256i
#define simd__float __m256
#define simd__and_ix(a, b) _mm256_and_si256(a, b)
#define simd__or_ix(a, b) _mm256_or_si256(a, b)
#define simd__loadu_ix(a) _mm256_loadu_si256(a)
#define simd__storeu_ix(ptr, v) _mm256_storeu_si256(ptr, v)
#define simd__setzero_ix() _mm256_setzero_si256()
#define simd__setzero_ps() _mm256_setzero_ps()
#define simd__cmpgt_ps(a, b) _mm256_cmp_ps(a, b, _CMP_GT_OQ)
#else
#define simd_prefix_float(name) _mm_##name
#define SINM_SIMD_WIDTH 4
#define simd__int __m128i
#define simd__float __m128
#define simd__and_ix(a, b) _mm_and_si128(a, b)
#define simd__or_ix(a, b) _mm_or_si128(a, b)
#define simd__loadu_ix(a) _mm_loadu_si128(a)
#define simd__storeu_ix(ptr, v) _mm_storeu_si128(ptr, v)
#define simd__setzero_ix() _mm_setzero_si128()
#define simd__setzero_ps() _mm_setzero_ps()
#define simd__cmpgt_ps(a, b) _mm_cmpgt_ps(a, b)
#endif // __AVX2__

#define simd__set1_epi32(a) simd_prefix_float(set1_epi32(a))
#define simd__and_ps(a, b) simd_prefix_float(and_ps(a, b))
#define simd__andnot_ps(a, b) simd_prefix_float(andnot_ps(a, b))
#define simd__add_epi32(a, b) simd_prefix_float(add_epi32(a, b))
#define simd__sub_epi32(a, b) simd_prefix_float(sub_epi32(a, b))

#if defined(__AVX2__) || defined(__SSE4_1__)
#define simd__max_epi32(a, b) simd_prefix_float(max_epi32(a, b))
#define simd__min_epi32(a, b) simd_prefix_float(min_epi32(a, b))
#else
static sinm__inline __m128i sinm__sse2_max_epi32(__m128i a, __m128i b) {
    __m128i mask = _mm_cmpgt_epi32(a, b);
    return _mm_or_si128(_mm_and_si128(mask, a), _mm_andnot_si128(mask, b));
}
static sinm__inline __m128i sinm__sse2_min_epi32(__m128i a, __m128i b) {
    __m128i mask = _mm_cmpgt_epi32(b, a);
    return _mm_or_si128(_mm_and_si128(mask, a), _mm_andnot_si128(mask, b));
}
#define simd__max_epi32(a, b) sinm__sse2_max_epi32(a, b)
#define simd__min_epi32(a, b) sinm__sse2_min_epi32(a, b)
#endif

#define simd__loadu_ps(a) simd_prefix_float(loadu_ps(a))
#define simd__srli_epi32(a, i) simd_prefix_float(srli_epi32(a, i))
#define simd__slli_epi32(a, i) simd_prefix_float(slli_epi32(a, i))
#define simd__set1_ps(a) simd_prefix_float(set1_ps(a))
#define simd__cvtepi32_ps(a) simd_prefix_float(cvtepi32_ps(a))
#define simd__cvtps_epi32(a) simd_prefix_float(cvtps_epi32(a))
#define simd__storeu_ps(ptr, v) simd_prefix_float(storeu_ps(ptr, v))
#define simd__add_ps(a, b) simd_prefix_float(add_ps(a, b))
#define simd__sub_ps(a, b) simd_prefix_float(sub_ps(a, b))
#define simd__mul_ps(a, b) simd_prefix_float(mul_ps(a, b))
#define simd__max_ps(a, b) simd_prefix_float(max_ps(a, b))
#define simd__sqrt_ps(a) simd_prefix_float(sqrt_ps(a))
#define simd__cmp_ps(a, b, c) simd_prefix_float(cmp_ps(a, b, c))
#define simd__div_ps(a, b) simd_prefix_float(div_ps(a, b))
#define simd__cvtss_f32(a) simd_prefix_float(cvtss_f32(a))
#endif // SINM_USE_SIMD

#define sinm__min(a, b) ((a) < (b) ? (a) : (b))
#define sinm__max(a, b) ((a) > (b) ? (a) : (b))

typedef struct
{
    float x, y, z;
} sinm__v3;

sinm__inline static float
sinm__length(float x, float y, float z)
{
    return sqrtf(x * x + y * y + z * z);
}

#if SINM_USE_SIMD
sinm__inline static simd__float
sinm__length_simd(simd__float x, simd__float y, simd__float z)
{
    return simd__sqrt_ps(simd__add_ps(simd__add_ps(simd__mul_ps(x, x), simd__mul_ps(y, y)), simd__mul_ps(z, z)));
}
#endif

sinm__inline static sinm__v3
sinm__normalized(float x, float y, float z)
{
    sinm__v3 result;
    float len = sinm__length(x, y, z);

    if (len > 1e-04f) {
        float invLen = 1.0f / len;
        result.x = x * invLen;
        result.y = y * invLen;
        result.z = z * invLen;
    } else {
        result.x = result.y = result.z = 0.0f;
    }

    return result;
}

sinm__inline static uint32_t
sinm__lightness_average(uint32_t r, uint32_t g, uint32_t b)
{
    return (sinm__max(sinm__max(r, g), b) + sinm__min(sinm__min(r, g), b)) / 2;
}

sinm__inline static uint32_t
sinm__average(uint32_t r, uint32_t g, uint32_t b)
{
    return (r + g + b + 1) / 3; // Rounds to nearest. A third never lands on a half
}

// NOTE: bias is based on human eye sensitivity
// Adds in the same order as the SIMD version so that both give the same result
sinm__inline static uint32_t
sinm__luminance(uint32_t r, uint32_t g, uint32_t b)
{
    float sum = 0.21f * r + (0.72f * g + 0.07f * b);
    // Floats have no fraction bits from 2^23 up, so adding it rounds to nearest with halves to even, like cvtps.
    // This is much faster than calling lrintf. With -ffast-math it may truncate instead.
#if (defined(__i386__) || defined(__x86_64__)) && !defined(__SSE_MATH__)
    // x87 math keeps the fraction bits unless the sum goes through memory. GCC does this on 32 bit x86 without SSE
    volatile float rounded = sum + 8388608.0f;
    return (uint32_t)(rounded - 8388608.0f);
#else
    return (uint32_t)((sum + 8388608.0f) - 8388608.0f);
#endif
}

sinm__inline static uint32_t
sinm__greyscale_from_byte(uint8_t c)
{
    return (c | c << 8u | c << 16u | 255u << 24u);
}

static sinm__inline sinm__v3
sinm__rgba_to_v3(uint32_t c)
{
    sinm__v3 result = {(float)((c >> 0) & 0xFFu) - 127.0f, (float)((c >> 8) & 0xFFu) - 127.0f, (float)((c >> 16) & 0xFFu) - 127.0f};

    return result;
}

#if SINM_USE_SIMD
static sinm__inline void
sinm__rgba_to_v3_simd(simd__int c, simd__float *x, simd__float *y, simd__float *z)
{
    simd__int ff = simd__set1_epi32(0xFF);
    simd__int v127 = simd__set1_epi32(127);
    *x = simd__cvtepi32_ps(simd__sub_epi32(simd__and_ix(simd__srli_epi32(c, 0), ff), v127));
    *y = simd__cvtepi32_ps(simd__sub_epi32(simd__and_ix(simd__srli_epi32(c, 8), ff), v127));
    *z = simd__cvtepi32_ps(simd__sub_epi32(simd__and_ix(simd__srli_epi32(c, 16), ff), v127));
}
#endif

static sinm__inline uint32_t
sinm__unit_vector_to_rgba(sinm__v3 v)
{
    // Rounds to nearest like the SIMD version. Otherwise the border columns would not match the rest of the image
    uint32_t r = (uint32_t)((1.0f + v.x) * 127.0f + 0.5f);
    uint32_t g = (uint32_t)((1.0f + v.y) * 127.0f + 0.5f);
    uint32_t b = (uint32_t)((1.0f + v.z) * 127.0f + 0.5f);
    return r | g << 8u | b << 16u | 255u << 24u;
}

#if SINM_USE_SIMD
static sinm__inline simd__int
sinm__v3_to_rgba_simd(simd__float x, simd__float y, simd__float z)
{
    simd__float one = simd__set1_ps(1.0f);
    simd__float v127 = simd__set1_ps(127.0f);
    simd__int a = simd__set1_epi32(255u << 24u);
    simd__int r = simd__cvtps_epi32(simd__mul_ps(simd__add_ps(one, x), v127));
    simd__int g = simd__cvtps_epi32(simd__mul_ps(simd__add_ps(one, y), v127));
    simd__int b = simd__cvtps_epi32(simd__mul_ps(simd__add_ps(one, z), v127));
    simd__int c = simd__or_ix(simd__or_ix(simd__or_ix(r, simd__slli_epi32(g, 8)), simd__slli_epi32(b, 16)), a);
    return c;
}
#endif

#if SINM_USE_SIMD
// Writes 4 vectors as x y z x y z...
static sinm__inline void
sinm__store_v3_x4(float *out, __m128 x, __m128 y, __m128 z)
{
    __m128 xy = _mm_shuffle_ps(x, y, _MM_SHUFFLE(2, 0, 2, 0)); // x0 x2 y0 y2
    __m128 yz = _mm_shuffle_ps(y, z, _MM_SHUFFLE(3, 1, 3, 1)); // y1 y3 z1 z3
    __m128 zx = _mm_shuffle_ps(z, x, _MM_SHUFFLE(3, 1, 2, 0)); // z0 z2 x1 x3
    _mm_storeu_ps(out + 0, _mm_shuffle_ps(xy, zx, _MM_SHUFFLE(2, 0, 2, 0)));
    _mm_storeu_ps(out + 4, _mm_shuffle_ps(yz, xy, _MM_SHUFFLE(3, 1, 2, 0)));
    _mm_storeu_ps(out + 8, _mm_shuffle_ps(zx, yz, _MM_SHUFFLE(3, 1, 3, 1)));
}

static sinm__inline void
sinm__store_v3_simd(float *out, simd__float x, simd__float y, simd__float z)
{
#ifdef __AVX2__
    sinm__store_v3_x4(out, _mm256_castps256_ps128(x), _mm256_castps256_ps128(y), _mm256_castps256_ps128(z));
    sinm__store_v3_x4(out + 12, _mm256_extractf128_ps(x, 1), _mm256_extractf128_ps(y, 1), _mm256_extractf128_ps(z, 1));
#else
    sinm__store_v3_x4(out, x, y, z);
#endif
}
#endif

// Returns 0 if the image is empty or its size in bytes does not fit in size_t
static int
sinm__valid_size(int32_t w, int32_t h, size_t bytesPerPixel)
{
    return w > 0 && h > 0 && (size_t)w <= ((size_t)-1) / bytesPerPixel / (size_t)h;
}

// "i" can be at most one image size outside of the image
sinm__inline static int32_t
sinm__edge_index(int32_t i, int32_t count, sinm_edge_mode edge)
{
    if (edge == sinm_edge_wrap) {
        return (i < 0) ? i + count : (i >= count) ? i - count : i;
    }
    return sinm__min(count - 1, sinm__max(0, i));
}

static void
sinm__height_map_row(const uint32_t *in, float *heights, int32_t count, sinm_greyscale_type type)
{
    switch (type) {
        case sinm_greyscale_none: {
            for (int32_t i = 0; i < count; ++i) {
                heights[i] = (float)(in[i] & 0xFFu) * (1.0f / 255.0f);
            }
        } break;

        case sinm_greyscale_lightness: {
            for (int32_t i = 0; i < count; ++i) {
                uint32_t r = in[i] & 0xFFu, g = (in[i] >> 8) & 0xFFu, b = (in[i] >> 16) & 0xFFu;
                uint32_t sum = sinm__max(sinm__max(r, g), b) + sinm__min(sinm__min(r, g), b);
                heights[i] = (float)sum * (1.0f / 510.0f);
            }
        } break;

        case sinm_greyscale_average: {
            for (int32_t i = 0; i < count; ++i) {
                uint32_t r = in[i] & 0xFFu, g = (in[i] >> 8) & 0xFFu, b = (in[i] >> 16) & 0xFFu;
                heights[i] = (float)(r + g + b) * (1.0f / 765.0f);
            }
        } break;

        case sinm_greyscale_luminance: {
            for (int32_t i = 0; i < count; ++i) {
                uint32_t r = in[i] & 0xFFu, g = (in[i] >> 8) & 0xFFu, b = (in[i] >> 16) & 0xFFu;
                heights[i] = (0.21f * r + (0.72f * g + 0.07f * b)) * (1.0f / 255.0f);
            }
        } break;
        default: {
            // INVALID OPTION
            assert(0);
        } break;
    }
}

#if SINM_USE_SIMD
static void
sinm__height_map_row_simd(const uint32_t *in, float *heights, int32_t count, sinm_greyscale_type type)
{
    simd__int ff = simd__set1_epi32(0xFF);
    int32_t simdCount = count - count % SINM_SIMD_WIDTH;

    switch (type) {
        case sinm_greyscale_none: {
            simd__float toUnit = simd__set1_ps(1.0f / 255.0f);
            for (int32_t i = 0; i < simdCount; i += SINM_SIMD_WIDTH) {
                simd__int r = simd__and_ix(simd__loadu_ix((simd__int *)&in[i]), ff);
                simd__storeu_ps(&heights[i], simd__mul_ps(simd__cvtepi32_ps(r), toUnit));
            }
        } break;

        case sinm_greyscale_lightness: {
            simd__float toUnit = simd__set1_ps(1.0f / 510.0f);
            for (int32_t i = 0; i < simdCount; i += SINM_SIMD_WIDTH) {
                simd__int c = simd__loadu_ix((simd__int *)&in[i]);
                simd__int r = simd__and_ix(c, ff);
                simd__int g = simd__and_ix(simd__srli_epi32(c, 8), ff);
                simd__int b = simd__and_ix(simd__srli_epi32(c, 16), ff);
                simd__int max = simd__max_epi32(simd__max_epi32(r, g), b);
                simd__int min = simd__min_epi32(simd__min_epi32(r, g), b);
                simd__storeu_ps(&heights[i], simd__mul_ps(simd__cvtepi32_ps(simd__add_epi32(max, min)), toUnit));
            }
        } break;

        case sinm_greyscale_average: {
            simd__float toUnit = simd__set1_ps(1.0f / 765.0f);
            for (int32_t i = 0; i < simdCount; i += SINM_SIMD_WIDTH) {
                simd__int c = simd__loadu_ix((simd__int *)&in[i]);
                simd__int r = simd__and_ix(c, ff);
                simd__int g = simd__and_ix(simd__srli_epi32(c, 8), ff);
                simd__int b = simd__and_ix(simd__srli_epi32(c, 16), ff);
                simd__int sum = simd__add_epi32(simd__add_epi32(r, g), b);
                simd__storeu_ps(&heights[i], simd__mul_ps(simd__cvtepi32_ps(sum), toUnit));
            }
        } break;

        case sinm_greyscale_luminance: {
            simd__float toUnit = simd__set1_ps(1.0f / 255.0f);
            simd__float rBias = simd__set1_ps(0.21f);
            simd__float gBias = simd__set1_ps(0.72f);
            simd__float bBias = simd__set1_ps(0.07f);
            for (int32_t i = 0; i < simdCount; i += SINM_SIMD_WIDTH) {
                simd__int c = simd__loadu_ix((simd__int *)&in[i]);
                simd__float r = simd__cvtepi32_ps(simd__and_ix(c, ff));
                simd__float g = simd__cvtepi32_ps(simd__and_ix(simd__srli_epi32(c, 8), ff));
                simd__float b = simd__cvtepi32_ps(simd__and_ix(simd__srli_epi32(c, 16), ff));
                simd__float gb = simd__add_ps(simd__mul_ps(g, gBias), simd__mul_ps(b, bBias));
                simd__storeu_ps(&heights[i], simd__mul_ps(simd__add_ps(simd__mul_ps(r, rBias), gb), toUnit));
            }
        } break;
        default: {
            // INVALID OPTION
            assert(0);
        } break;
    }

    sinm__height_map_row(in + simdCount, heights + simdCount, count - simdCount, type);
}
#endif

SINM_DEF void
sinm_height_map_buffer(const uint32_t *in, float *heights, int32_t w, int32_t h, sinm_greyscale_type type)
{
    for (int32_t y = 0; y < h; ++y) {
        size_t row = (size_t)y * w;
#if SINM_USE_SIMD
        sinm__height_map_row_simd(in + row, heights + row, w, type);
#else
        sinm__height_map_row(in + row, heights + row, w, type);
#endif
    }
}

static void
sinm__generate_gaussian_box(int32_t *outRadii, int32_t n, float radius)
{
    float wIdeal = sqrtf((12.0f * radius * radius / (float)n) + 1.0f);
    int32_t wl = (int32_t)floorf(wIdeal);
    if (wl % 2 == 0)
        --wl;
    int32_t wu = wl + 2;

    float mIdeal = (12.0f * radius * radius - (float)n * wl * wl - 4.0f * n * wl - 3.0f * n) / (-4.0f * wl - 4.0f);
    int32_t m = (int32_t)roundf(mIdeal);

    for (int32_t i = 0; i < n; ++i) {
        outRadii[i] = (((i < m) ? wl : wu) - 1) / 2;
    }
}

// NOTE: decently optimized box blur based on
// http://blog.ivank.net/fastest-gaussian-blur.html
// The running sums are doubles. Floats would collect rounding errors along the row, which show up as slopes in flat areas.
static void
sinm__box_blur_h(const float *in, float *out, int32_t w, int32_t h, int32_t r, sinm_edge_mode edge)
{
    double invSize = 1.0 / (r + r + 1);
    for (int32_t y = 0; y < h; ++y) {
        const float *inRow = in + (size_t)y * w;
        float *outRow = out + (size_t)y * w;

        // Start with the box centered one pixel left of the image
        double sum = 0.0;
        for (int32_t x = -r - 1; x < r; ++x) {
            sum += inRow[sinm__edge_index(x, w, edge)];
        }

        int32_t x = 0;
        for (; x <= r; ++x) {
            sum += (double)inRow[sinm__edge_index(x + r, w, edge)] - inRow[sinm__edge_index(x - r - 1, w, edge)];
            outRow[x] = (float)(sum * invSize);
        }
        for (; x < w - r; ++x) {
            sum += (double)inRow[x + r] - inRow[x - r - 1];
            outRow[x] = (float)(sum * invSize);
        }
        for (; x < w; ++x) {
            sum += (double)inRow[sinm__edge_index(x + r, w, edge)] - inRow[x - r - 1];
            outRow[x] = (float)(sum * invSize);
        }
    }
}

#define SINM_BLUR_STRIP_WIDTH 1024

// NOTE: walking down one column at a time misses the cache on nearly every pixel, so this goes row by row
// and keeps a running sum per column. Working in strips keeps the sums in a small buffer on the stack.
static void
sinm__box_blur_v(const float *in, float *out, int32_t w, int32_t h, int32_t r, sinm_edge_mode edge)
{
    double sums[SINM_BLUR_STRIP_WIDTH];
    double invSize = 1.0 / (r + r + 1);

    for (int32_t xs = 0; xs < w; xs += SINM_BLUR_STRIP_WIDTH) {
        int32_t count = sinm__min(SINM_BLUR_STRIP_WIDTH, w - xs);

        // Start with the box centered one row above the image
        for (int32_t x = 0; x < count; ++x) {
            sums[x] = 0.0;
        }
        for (int32_t y = -r - 1; y < r; ++y) {
            const float *row = in + (size_t)sinm__edge_index(y, h, edge) * w + xs;
            for (int32_t x = 0; x < count; ++x) {
                sums[x] += row[x];
            }
        }

        for (int32_t y = 0; y < h; ++y) {
            const float *enter = in + (size_t)sinm__edge_index(y + r, h, edge) * w + xs;
            const float *leave = in + (size_t)sinm__edge_index(y - r - 1, h, edge) * w + xs;
            float *outRow = out + (size_t)y * w + xs;
            for (int32_t x = 0; x < count; ++x) {
                sums[x] += (double)enter[x] - leave[x];
                outRow[x] = (float)(sums[x] * invSize);
            }
        }
    }
}

SINM_DEF int
sinm_blur_height_map(float *heights, float *temp, int32_t w, int32_t h, float radius, sinm_edge_mode edge)
{
    if (!sinm__valid_size(w, h, sizeof(uint32_t))) {
        return 0;
    }
    if (!(radius >= 1.0f)) {
        return 1;
    }

    float *allocated = NULL;
    if (!temp) {
        temp = allocated = (float *)SINM_MALLOC((size_t)w * h * sizeof(float));
        if (!temp) {
            return 0;
        }
    }

    // Ensure radius is not greater than half of width or height (whichever is smaller).
    radius = sinm__min((float)(sinm__min(w, h) / 2), radius);

    int32_t boxes[3];
    sinm__generate_gaussian_box(boxes, 3, radius);

    // A box can still come out wider than the image, so limit each one to what fits in both directions.
    int32_t maxBoxRadius = (sinm__min(w, h) - 1) / 2;

    for (int32_t i = 0; i < 3; ++i) {
        int32_t boxRadius = sinm__min(boxes[i], maxBoxRadius);
        if (boxRadius > 0) {
            sinm__box_blur_h(heights, temp, w, h, boxRadius, edge);
            sinm__box_blur_v(temp, heights, w, h, boxRadius, edge);
        }
    }

    if (allocated) {
        SINM_FREE(allocated);
    }
    return 1;
}

typedef struct
{
    float scale;
    float yDir;
    float side;   // Weight of the outer two rows or columns of the 3x3 kernel
    float middle; // Weight of the center one
    sinm_edge_mode edge;
} sinm__normal_params;

// Returns 0 if the kernel is invalid
static int
sinm__get_normal_params(sinm__normal_params *out, const sinm_options *options)
{
    out->scale = options->scale;
    out->yDir = (options->flipY) ? -1.0f : 1.0f;
    out->edge = options->edge;

    // Every kernel has side + middle + side = 4, so that "scale" gives the same strength with all of them
    switch (options->kernel) {
        case sinm_kernel_sobel: {
            out->side = 1.0f;
            out->middle = 2.0f;
        } break;

        case sinm_kernel_scharr: {
            out->side = 0.75f;
            out->middle = 2.5f;
        } break;

        case sinm_kernel_central: {
            out->side = 0.0f;
            out->middle = 4.0f;
        } break;
        default: {
            return 0;
        }
    }
    return 1;
}

// Does the pixels from "xs" to "xe" of a row. "row0" is the row above and "row2" the row below.
// Writes to "vectors" as 3 floats per pixel, or to "colors" when "vectors" is NULL.
static void
sinm__normals_row(const float *row0,
                  const float *row1,
                  const float *row2,
                  uint32_t *colors,
                  float *vectors,
                  int32_t xs,
                  int32_t xe,
                  int32_t w,
                  const sinm__normal_params *params)
{
    float side = params->side;
    float middle = params->middle;

    for (int32_t x = xs; x < xe; ++x) {
        int32_t x0 = sinm__edge_index(x - 1, w, params->edge);
        int32_t x2 = sinm__edge_index(x + 1, w, params->edge);

        float left = (row0[x0] + row2[x0]) * side + row1[x0] * middle;
        float right = (row0[x2] + row2[x2]) * side + row1[x2] * middle;
        float top = (row0[x0] + row0[x2]) * side + row0[x] * middle;
        float bottom = (row2[x0] + row2[x2]) * side + row2[x] * middle;

        // A normal leans away from the higher side
        float nx = (left - right) * params->scale;
        float ny = (top - bottom) * params->scale * params->yDir;
        sinm__v3 normal = sinm__normalized(nx, ny, 1.0f);
        if (vectors) {
            vectors[(size_t)x * 3 + 0] = normal.x;
            vectors[(size_t)x * 3 + 1] = normal.y;
            vectors[(size_t)x * 3 + 2] = normal.z;
        } else {
            colors[x] = sinm__unit_vector_to_rgba(normal);
        }
    }
}

#if SINM_USE_SIMD
// Does as many pixels as it can and returns where it stopped. The first and last columns are never included.
static int32_t
sinm__normals_row_simd(const float *row0,
                       const float *row1,
                       const float *row2,
                       uint32_t *colors,
                       float *vectors,
                       int32_t w,
                       const sinm__normal_params *params)
{
    simd__float scale = simd__set1_ps(params->scale);
    simd__float yDir = simd__set1_ps(params->yDir);
    simd__float side = simd__set1_ps(params->side);
    simd__float middle = simd__set1_ps(params->middle);
    simd__float simd1 = simd__set1_ps(1.0f);
    int32_t xEnd = 1 + sinm__max(0, w - 2) / SINM_SIMD_WIDTH * SINM_SIMD_WIDTH;

    for (int32_t x = 1; x < xEnd; x += SINM_SIMD_WIDTH) {
        // Each lane is a different pixel. Names are row then column of the 3x3 neighbourhood.
        simd__float p00 = simd__loadu_ps(&row0[x - 1]);
        simd__float p01 = simd__loadu_ps(&row0[x]);
        simd__float p02 = simd__loadu_ps(&row0[x + 1]);
        simd__float p10 = simd__loadu_ps(&row1[x - 1]);
        simd__float p12 = simd__loadu_ps(&row1[x + 1]);
        simd__float p20 = simd__loadu_ps(&row2[x - 1]);
        simd__float p21 = simd__loadu_ps(&row2[x]);
        simd__float p22 = simd__loadu_ps(&row2[x + 1]);

        simd__float left = simd__add_ps(simd__mul_ps(simd__add_ps(p00, p20), side), simd__mul_ps(p10, middle));
        simd__float right = simd__add_ps(simd__mul_ps(simd__add_ps(p02, p22), side), simd__mul_ps(p12, middle));
        simd__float top = simd__add_ps(simd__mul_ps(simd__add_ps(p00, p02), side), simd__mul_ps(p01, middle));
        simd__float bottom = simd__add_ps(simd__mul_ps(simd__add_ps(p20, p22), side), simd__mul_ps(p21, middle));

        simd__float nx = simd__mul_ps(simd__sub_ps(left, right), scale);
        simd__float ny = simd__mul_ps(simd__mul_ps(simd__sub_ps(top, bottom), scale), yDir);

        simd__float invLen = simd__div_ps(simd1, sinm__length_simd(nx, ny, simd1));
        nx = simd__mul_ps(nx, invLen);
        ny = simd__mul_ps(ny, invLen);
        if (vectors) {
            sinm__store_v3_simd(&vectors[(size_t)x * 3], nx, ny, invLen);
        } else {
            simd__storeu_ix((simd__int *)&colors[x], sinm__v3_to_rgba_simd(nx, ny, invLen));
        }
    }

    return xEnd;
}
#endif

static void
sinm__heights_to_normals(const float *heights,
                         uint32_t *colors,
                         float *vectors,
                         int32_t w,
                         int32_t h,
                         const sinm__normal_params *params)
{
    for (int32_t y = 0; y < h; ++y) {
        const float *row0 = heights + (size_t)sinm__edge_index(y - 1, h, params->edge) * w;
        const float *row1 = heights + (size_t)y * w;
        const float *row2 = heights + (size_t)sinm__edge_index(y + 1, h, params->edge) * w;
        uint32_t *colorRow = vectors ? NULL : colors + (size_t)y * w;
        float *vectorRow = vectors ? vectors + (size_t)y * w * 3 : NULL;
        int32_t x = 0;
#if SINM_USE_SIMD
        // The border columns read past the edge, so they are left to the scalar version along with any remainder.
        x = sinm__normals_row_simd(row0, row1, row2, colorRow, vectorRow, w, params);
        sinm__normals_row(row0, row1, row2, colorRow, vectorRow, 0, 1, w, params);
#endif
        sinm__normals_row(row0, row1, row2, colorRow, vectorRow, x, w, w, params);
    }
}

static void
sinm__normalize(uint32_t *in, int32_t w, int32_t h, float scale, int flipY)
{
    float yDir = (flipY) ? -1.0f : 1.0f;
    ptrdiff_t count = (ptrdiff_t)w * h;
    for (ptrdiff_t i = 0; i < count; ++i) {
        sinm__v3 v = sinm__rgba_to_v3(in[i]);
        in[i] = sinm__unit_vector_to_rgba(sinm__normalized(v.x * scale, v.y * scale * yDir, v.z));
    }
}

#if SINM_USE_SIMD
static void
sinm__normalize_simd(uint32_t *in, int32_t w, int32_t h, float scale, int flipY)
{
    ptrdiff_t count = (ptrdiff_t)w * h;
    int32_t remainder = (int32_t)(count % SINM_SIMD_WIDTH);
    uint32_t *offset_in = in + (count - remainder);
    simd__float simdScale = simd__set1_ps(scale);
    simd__float simdFlipY = simd__set1_ps((flipY) ? -1.0f : 1.0f);
    simd__float minLen = simd__set1_ps(1e-04f);
    for (ptrdiff_t i = 0; i < count - remainder; i += SINM_SIMD_WIDTH) {
        simd__int pixel = simd__loadu_ix((simd__int *)&in[i]);
        simd__float x, y, z;
        sinm__rgba_to_v3_simd(pixel, &x, &y, &z);
        x = simd__mul_ps(x, simdScale);
        y = simd__mul_ps(simd__mul_ps(y, simdScale), simdFlipY);

        // Zero length vectors stay zero, same as sinm__normalized
        simd__float len = sinm__length_simd(x, y, z);
        simd__float invLen = simd__div_ps(simd__set1_ps(1.0f), len);
        invLen = simd__and_ps(invLen, simd__cmpgt_ps(len, minLen));
        x = simd__mul_ps(x, invLen);
        y = simd__mul_ps(y, invLen);
        z = simd__mul_ps(z, invLen);
        simd__storeu_ix((simd__int *)&in[i], sinm__v3_to_rgba_simd(x, y, z));
    }

    sinm__normalize(offset_in, 1, remainder, scale, flipY);
}
#endif

SINM_DEF void
sinm_normalize(uint32_t *in, int32_t w, int32_t h, float scale, int flipY)
{
#if SINM_USE_SIMD
    sinm__normalize_simd(in, w, h, scale, flipY);
#else
    sinm__normalize(in, w, h, scale, flipY);
#endif
}

// Adds the slopes of two normals, which is the same as adding the heights they came from. The slopes of a normal are
// x / z and y / z. Multiplying the sum with both z values gives the same direction without dividing.
static void
sinm__blend_normals_row(const uint32_t *in1, const uint32_t *in2, uint32_t *out, int32_t count)
{
    for (int32_t i = 0; i < count; ++i) {
        sinm__v3 a = sinm__rgba_to_v3(in1[i]);
        sinm__v3 b = sinm__rgba_to_v3(in2[i]);

        // A z of 0 would be infinitely steep. Half of the smallest step above it keeps every sum valid
        a.z = sinm__max(a.z, 0.5f);
        b.z = sinm__max(b.z, 0.5f);

        out[i] = sinm__unit_vector_to_rgba(sinm__normalized(a.x * b.z + b.x * a.z, a.y * b.z + b.y * a.z, a.z * b.z));
    }
}

#if SINM_USE_SIMD
static void
sinm__blend_normals_row_simd(const uint32_t *in1, const uint32_t *in2, uint32_t *out, int32_t count)
{
    simd__float simd1 = simd__set1_ps(1.0f);
    simd__float minZ = simd__set1_ps(0.5f);
    int32_t simdCount = count - count % SINM_SIMD_WIDTH;

    for (int32_t i = 0; i < simdCount; i += SINM_SIMD_WIDTH) {
        simd__float ax, ay, az, bx, by, bz;
        sinm__rgba_to_v3_simd(simd__loadu_ix((simd__int *)&in1[i]), &ax, &ay, &az);
        sinm__rgba_to_v3_simd(simd__loadu_ix((simd__int *)&in2[i]), &bx, &by, &bz);
        az = simd__max_ps(az, minZ);
        bz = simd__max_ps(bz, minZ);

        simd__float x = simd__add_ps(simd__mul_ps(ax, bz), simd__mul_ps(bx, az));
        simd__float y = simd__add_ps(simd__mul_ps(ay, bz), simd__mul_ps(by, az));
        simd__float z = simd__mul_ps(az, bz);

        simd__float invLen = simd__div_ps(simd1, sinm__length_simd(x, y, z));
        simd__int color = sinm__v3_to_rgba_simd(simd__mul_ps(x, invLen), simd__mul_ps(y, invLen), simd__mul_ps(z, invLen));
        simd__storeu_ix((simd__int *)&out[i], color);
    }

    sinm__blend_normals_row(in1 + simdCount, in2 + simdCount, out + simdCount, count - simdCount);
}
#endif

SINM_DEF void
sinm_blend_normal_maps_buffer(const uint32_t *in1, const uint32_t *in2, uint32_t *out, int32_t w, int32_t h)
{
    for (int32_t y = 0; y < h; ++y) {
        size_t row = (size_t)y * w;
#if SINM_USE_SIMD
        sinm__blend_normals_row_simd(in1 + row, in2 + row, out + row, w);
#else
        sinm__blend_normals_row(in1 + row, in2 + row, out + row, w);
#endif
    }
}

SINM_DEF uint32_t *
sinm_blend_normal_maps(const uint32_t *in1, const uint32_t *in2, int32_t w, int32_t h)
{
    if (!sinm__valid_size(w, h, sizeof(uint32_t))) {
        return NULL;
    }

    uint32_t *result = (uint32_t *)SINM_MALLOC((size_t)w * h * sizeof(uint32_t));
    if (result) {
        sinm_blend_normal_maps_buffer(in1, in2, result, w, h);
    }
    return result;
}

static void
sinm__composite(const uint32_t *in1, const uint32_t *in2, uint32_t *out, int32_t w, int32_t h)
{
    ptrdiff_t count = (ptrdiff_t)w * h;
    for (ptrdiff_t i = 0; i < count; ++i) {
        uint32_t c1 = in1[i];
        uint32_t c2 = in2[i];
        uint32_t r1 = c1 & 0xFFu;
        uint32_t r2 = c2 & 0xFFu;
        uint32_t g1 = (c1 >> 8) & 0xFFu;
        uint32_t g2 = (c2 >> 8) & 0xFFu;
        uint32_t b1 = (c1 >> 16) & 0xFFu;
        uint32_t b2 = (c2 >> 16) & 0xFFu;
        uint32_t r = (r1 + r2) >> 1;
        uint32_t g = (g1 + g2) >> 1;
        uint32_t b = (b1 + b2) >> 1;
        out[i] = (r | g << 8u | b << 16u | 255u << 24u);
    }
}

#if SINM_USE_SIMD
static void
sinm__composite_simd(const uint32_t *in1, const uint32_t *in2, uint32_t *out, int32_t w, int32_t h)
{
    simd__int ff = simd__set1_epi32(0xFF);
    simd__int alpha = simd__slli_epi32(ff, 24);
    ptrdiff_t count = (ptrdiff_t)w * h;
    int32_t remainder = (int32_t)(count % SINM_SIMD_WIDTH);
    const uint32_t *offset_in1 = in1 + (count - remainder);
    const uint32_t *offset_in2 = in2 + (count - remainder);
    uint32_t *offset_out = out + (count - remainder);
    for (ptrdiff_t i = 0; i < count - remainder; i += SINM_SIMD_WIDTH) {
        simd__int c1 = simd__loadu_ix((simd__int *)&in1[i]);
        simd__int c2 = simd__loadu_ix((simd__int *)&in2[i]);

        simd__int r1 = simd__and_ix(c1, ff);
        simd__int r2 = simd__and_ix(c2, ff);
        simd__int g1 = simd__and_ix(simd__srli_epi32(c1, 8), ff);
        simd__int g2 = simd__and_ix(simd__srli_epi32(c2, 8), ff);
        simd__int b1 = simd__and_ix(simd__srli_epi32(c1, 16), ff);
        simd__int b2 = simd__and_ix(simd__srli_epi32(c2, 16), ff);

        simd__int r = simd__srli_epi32(simd__add_epi32(r1, r2), 1);
        simd__int g = simd__srli_epi32(simd__add_epi32(g1, g2), 1);
        simd__int b = simd__srli_epi32(simd__add_epi32(b1, b2), 1);

        simd__int final = simd__or_ix(simd__or_ix(simd__or_ix(r, simd__slli_epi32(g, 8)), simd__slli_epi32(b, 16)), alpha);

        simd__storeu_ix((simd__int *)&out[i], final);
    }

    sinm__composite(offset_in1, offset_in2, offset_out, 1, remainder);
}
#endif

SINM_DEF void
sinm_composite_buffer(const uint32_t *in1, const uint32_t *in2, uint32_t *out, int32_t w, int32_t h)
{
#if SINM_USE_SIMD
    sinm__composite_simd(in1, in2, out, w, h);
#else
    sinm__composite(in1, in2, out, w, h);
#endif
}

SINM_DEF uint32_t *
sinm_composite(const uint32_t *in1, const uint32_t *in2, int32_t w, int32_t h)
{
    uint32_t *result = (uint32_t *)SINM_MALLOC(sizeof(uint32_t) * w * h);
    if (result) {
        sinm_composite_buffer(in1, in2, result, w, h);
    }
    return result;
}

static void
sinm__greyscale(const uint32_t *in, uint32_t *out, int32_t w, int32_t h, sinm_greyscale_type type)
{
    ptrdiff_t count = (ptrdiff_t)w * h;
    switch (type) {
        case sinm_greyscale_none: {
            for (ptrdiff_t i = 0; i < count; ++i) {
                out[i] = sinm__greyscale_from_byte(in[i] & 0xFFu);
            }
        } break;

        case sinm_greyscale_lightness: {
            for (ptrdiff_t i = 0; i < count; ++i) {
                uint32_t c = in[i];
                uint32_t l = sinm__lightness_average(c & 0xFFu, (c >> 8) & 0xFFu, (c >> 16) & 0xFFu);
                out[i] = sinm__greyscale_from_byte(l);
            }
        } break;

        case sinm_greyscale_average: {
            for (ptrdiff_t i = 0; i < count; ++i) {
                uint32_t c = in[i];
                uint32_t l = sinm__average(c & 0xFFu, (c >> 8) & 0xFFu, (c >> 16) & 0xFFu);
                out[i] = sinm__greyscale_from_byte(l);
            }
        } break;

        case sinm_greyscale_luminance: {
            for (ptrdiff_t i = 0; i < count; ++i) {
                uint32_t c = in[i];
                uint32_t l = sinm__luminance(c & 0xFFu, (c >> 8) & 0xFFu, (c >> 16) & 0xFFu);
                out[i] = sinm__greyscale_from_byte(l);
            }
        } break;
        default: {
            // INVALID OPTION
            assert(0);
        } break;
    }
}

#if SINM_USE_SIMD
static void
sinm__simd_greyscale(const uint32_t *in, uint32_t *out, int32_t w, int32_t h, sinm_greyscale_type type)
{
    simd__int redMask = simd__set1_epi32(0xFF);
    simd__int greenMask = simd__set1_epi32(0xFF00u);
    simd__int blueMask = simd__set1_epi32(0xFF0000u);
    simd__int alpha = simd__set1_epi32(0xFF000000u);

    ptrdiff_t count = (ptrdiff_t)w * h;
    int32_t remainder = (int32_t)(count % SINM_SIMD_WIDTH);
    const uint32_t *offset_in = in + (count - remainder);
    uint32_t *offset_out = out + (count - remainder);

    switch (type) {
        case sinm_greyscale_none: {
            for (ptrdiff_t i = 0; i < count - remainder; i += SINM_SIMD_WIDTH) {
                simd__int r = simd__and_ix(simd__loadu_ix((simd__int *)&in[i]), redMask);
                r = simd__or_ix(simd__slli_epi32(r, 16), simd__or_ix(simd__slli_epi32(r, 8), simd__or_ix(r, alpha)));

                simd__storeu_ix((simd__int *)&out[i], r);
            }
        } break;

        case sinm_greyscale_lightness: {
            for (ptrdiff_t i = 0; i < count - remainder; i += SINM_SIMD_WIDTH) {
                simd__int c = simd__loadu_ix((simd__int *)&in[i]);
                simd__int r = simd__and_ix(c, redMask);
                simd__int g = simd__srli_epi32(simd__and_ix(c, greenMask), 8);
                simd__int b = simd__srli_epi32(simd__and_ix(c, blueMask), 16);

                simd__int max = simd__max_epi32(simd__max_epi32(r, g), b);
                simd__int min = simd__min_epi32(simd__min_epi32(r, g), b);
                simd__int l = simd__srli_epi32(simd__add_epi32(min, max), 1);

                l = simd__or_ix(simd__slli_epi32(l, 16), simd__or_ix(simd__slli_epi32(l, 8), simd__or_ix(l, alpha)));

                simd__storeu_ix((simd__int *)&out[i], l);
            }
        } break;

        case sinm_greyscale_average: {
            simd__float inverse3 = simd__set1_ps(1.0f / 3.0f);
            for (ptrdiff_t i = 0; i < count - remainder; i += SINM_SIMD_WIDTH) {
                simd__int c = simd__loadu_ix((simd__int *)&in[i]);
                simd__int r = simd__and_ix(c, redMask);
                simd__int g = simd__srli_epi32(simd__and_ix(c, greenMask), 8);
                simd__int b = simd__srli_epi32(simd__and_ix(c, blueMask), 16);

                simd__int s = simd__add_epi32(simd__add_epi32(r, g), b);
                s = simd__cvtps_epi32(simd__mul_ps(simd__cvtepi32_ps(s), inverse3));
                s = simd__or_ix(simd__slli_epi32(s, 16), simd__or_ix(simd__slli_epi32(s, 8), simd__or_ix(s, alpha)));

                simd__storeu_ix((simd__int *)&out[i], s);
            }
        } break;

        case sinm_greyscale_luminance: {
            simd__float rBias = simd__set1_ps(0.21f);
            simd__float gBias = simd__set1_ps(0.72f);
            simd__float bBias = simd__set1_ps(0.07f);

            for (ptrdiff_t i = 0; i < count - remainder; i += SINM_SIMD_WIDTH) {
                simd__int c = simd__loadu_ix((simd__int *)&in[i]);
                simd__float r = simd__cvtepi32_ps(simd__and_ix(c, redMask));
                simd__float g = simd__cvtepi32_ps(simd__srli_epi32(simd__and_ix(c, greenMask), 8));
                simd__float b = simd__cvtepi32_ps(simd__srli_epi32(simd__and_ix(c, blueMask), 16));

                r = simd__mul_ps(r, rBias);
                g = simd__mul_ps(g, gBias);
                b = simd__mul_ps(b, bBias);

                simd__int sum = simd__cvtps_epi32(simd__add_ps(r, simd__add_ps(g, b)));
                sum = simd__or_ix(simd__slli_epi32(sum, 16), simd__or_ix(simd__slli_epi32(sum, 8), simd__or_ix(sum, alpha)));

                simd__storeu_ix((simd__int *)&out[i], sum);
            }

        } break;
        default: {
            // INVALID OPTION
            assert(0);
        } break;
    }

    if (remainder) {
        sinm__greyscale(offset_in, offset_out, 1, remainder, type);
    }
}
#endif

SINM_DEF void
sinm_greyscale_buffer(const uint32_t *in, uint32_t *out, int32_t w, int32_t h, sinm_greyscale_type type)
{
#if SINM_USE_SIMD
    sinm__simd_greyscale(in, out, w, h, type);
#else
    sinm__greyscale(in, out, w, h, type);
#endif
}

SINM_DEF sinm_options
sinm_default_options(void)
{
    sinm_options result;
    result.scale = 1.0f;
    result.blurRadius = 0.0f;
    result.greyscale = sinm_greyscale_luminance;
    result.edge = sinm_edge_clamp;
    result.flipY = 0;
    result.kernel = sinm_kernel_sobel;
    return result;
}

static int
sinm__normal_map_from_heights(const float *heights, uint32_t *colors, float *vectors, int32_t w, int32_t h, const sinm_options *options)
{
    sinm_options defaults = sinm_default_options();
    if (!options) {
        options = &defaults;
    }

    sinm__normal_params params;
    size_t bytesPerPixel = vectors ? sizeof(float) * 3 : sizeof(uint32_t);
    if (!sinm__valid_size(w, h, bytesPerPixel) || !sinm__get_normal_params(&params, options)) {
        return 0;
    }

    if (!(options->blurRadius >= 1.0f)) {
        sinm__heights_to_normals(heights, colors, vectors, w, h, &params);
        return 1;
    }

    size_t size = (size_t)w * h * sizeof(float);
    float *blurred = (float *)SINM_MALLOC(size);
    if (!blurred) {
        return 0;
    }

    memcpy(blurred, heights, size);
    int result = sinm_blur_height_map(blurred, NULL, w, h, options->blurRadius, options->edge);
    if (result) {
        sinm__heights_to_normals(blurred, colors, vectors, w, h, &params);
    }
    SINM_FREE(blurred);
    return result;
}

static int
sinm__normal_map(const uint32_t *in, uint32_t *colors, float *vectors, int32_t w, int32_t h, const sinm_options *options)
{
    sinm_options defaults = sinm_default_options();
    if (!options) {
        options = &defaults;
    }

    sinm__normal_params params;
    size_t bytesPerPixel = vectors ? sizeof(float) * 3 : sizeof(uint32_t);
    if (!sinm__valid_size(w, h, bytesPerPixel) || !sinm__get_normal_params(&params, options)) {
        return 0;
    }
    if ((int)options->greyscale < 0 || options->greyscale >= sinm_greyscale_count) {
        return 0;
    }

    float *heights = (float *)SINM_MALLOC((size_t)w * h * sizeof(float));
    if (!heights) {
        return 0;
    }

    sinm_height_map_buffer(in, heights, w, h, options->greyscale);
    int result = sinm_blur_height_map(heights, NULL, w, h, options->blurRadius, options->edge);
    if (result) {
        sinm__heights_to_normals(heights, colors, vectors, w, h, &params);
    }
    SINM_FREE(heights);
    return result;
}

SINM_DEF int
sinm_normal_map_from_heights_buffer(const float *heights, uint32_t *out, int32_t w, int32_t h, const sinm_options *options)
{
    return sinm__normal_map_from_heights(heights, out, NULL, w, h, options);
}

SINM_DEF int
sinm_normal_map_from_heights_float_buffer(const float *heights, float *out, int32_t w, int32_t h, const sinm_options *options)
{
    return sinm__normal_map_from_heights(heights, NULL, out, w, h, options);
}

SINM_DEF int
sinm_normal_map_buffer(const uint32_t *in, uint32_t *out, int32_t w, int32_t h, const sinm_options *options)
{
    return sinm__normal_map(in, out, NULL, w, h, options);
}

SINM_DEF int
sinm_normal_map_float_buffer(const uint32_t *in, float *out, int32_t w, int32_t h, const sinm_options *options)
{
    return sinm__normal_map(in, NULL, out, w, h, options);
}

SINM_DEF uint32_t *
sinm_normal_map(const uint32_t *in, int32_t w, int32_t h, const sinm_options *options)
{
    if (!sinm__valid_size(w, h, sizeof(uint32_t))) {
        return NULL;
    }

    uint32_t *result = (uint32_t *)SINM_MALLOC((size_t)w * h * sizeof(uint32_t));
    if (result && !sinm_normal_map_buffer(in, result, w, h, options)) {
        SINM_FREE(result);
        result = NULL;
    }
    return result;
}

SINM_DEF float *
sinm_normal_map_float(const uint32_t *in, int32_t w, int32_t h, const sinm_options *options)
{
    if (!sinm__valid_size(w, h, sizeof(float) * 3)) {
        return NULL;
    }

    float *result = (float *)SINM_MALLOC((size_t)w * h * sizeof(float) * 3);
    if (result && !sinm_normal_map_float_buffer(in, result, w, h, options)) {
        SINM_FREE(result);
        result = NULL;
    }
    return result;
}

#ifdef __cplusplus
}
#endif

#endif // SI_NORMALMAP_IMPLEMENTATION
       /*
       Copyright (c) 2019 Jeremy Montgomery
       Permission is hereby granted, free of charge, to any person obtaining a copy of
       this software and associated documentation files (the "Software"), to deal in
       the Software without restriction, including without limitation the rights to
       use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
       of the Software, and to permit persons to whom the Software is furnished to do
       so, subject to the following conditions:
       The above copyright notice and this permission notice shall be included in all
       copies or substantial portions of the Software.
       THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
       IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
       FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
       AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
       LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
       OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
       SOFTWARE.
       */
