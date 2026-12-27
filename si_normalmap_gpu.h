/* MIT license. The full text is at the end of this file. */

/***************************************************************************
 * The GPU version of Sir Irk's normal map generator
 *
 * Makes the same normal maps as si_normalmap.h, with OpenGL 4.3 compute shaders. It takes the same options, and the results are
 * normally within 1 out of 255 of the CPU version. This is a separate file, so si_normalmap.h has nothing to do with OpenGL.
 *
 * Basic use:
 *     Put si_normalmap.h in the same folder, and #define SI_NORMALMAP_GPU_IMPLEMENTATION in one file before including this
 *     header to get the implementation. Otherwise this acts as a regular header file.
 *         #define SI_NORMALMAP_GPU_IMPLEMENTATION
 *         #include "si_normalmap_gpu.h"
 *
 *     That file gets the implementation of si_normalmap.h too. If the linker says that functions like sinm_normal_map are
 *     defined more than once, remove SI_NORMALMAP_IMPLEMENTATION from your other file.
 *
 *     ...make a window with an OpenGL 4.3 context, and make the context current
 *     const char *error;
 *     sinm_gpu *gpu = sinm_gpu_create((sinm_gpu_loader)glfwGetProcAddress, &error);
 *     uint32_t *nm = sinm_gpu_normal_map(gpu, in, w, h, &options);
 *     ...
 *     free(nm);
 *     sinm_gpu_destroy(gpu);
 *
 * This does not need any OpenGL headers or libraries. It gets the functions from the loader that you pass in.
 *
 * Every function needs the context that sinm_gpu_create was called with to be current. They put back the OpenGL state that
 * they change, and clear errors that glGetError has not returned yet.
 *
 * SI_NORMALMAP_STATIC, SINM_MALLOC and SINM_FREE work like in si_normalmap.h.
 *
 *
 * Changelog:
 *     1.0 First public version.
 *
 ***************************************************************************/

#ifndef SI_NORMALMAP_GPU_H
#define SI_NORMALMAP_GPU_H

#ifndef SI_NORMALMAP_H
#ifdef __has_include
#if !__has_include("si_normalmap.h")
#error "si_normalmap_gpu.h also needs si_normalmap.h. Copy it from https://github.com/Sir-Irk/si_normalmap into the same folder"
#endif
#endif
#include "si_normalmap.h"
#endif

#if SINM_VERSION_MAJOR != 2 || SINM_VERSION_MINOR < 1
#error "si_normalmap_gpu.h needs si_normalmap.h 2.1 or a newer 2.x"
#endif

#define SINM_GPU_VERSION_MAJOR 1
#define SINM_GPU_VERSION_MINOR 0

#ifdef __cplusplus
extern "C" {
#endif

typedef struct sinm_gpu sinm_gpu;

// Returns the address of an OpenGL function, or NULL. glfwGetProcAddress and SDL_GL_GetProcAddress work with a cast.
// wglGetProcAddress does not work on its own, because it leaves out the functions from OpenGL 1.1.
typedef void *(*sinm_gpu_loader)(const char *name);

// Functions that return an int return 1 on success and 0 on failure, and functions that return a buffer return NULL on failure.
// sinm_gpu_error says what went wrong. Nothing falls back to the CPU on its own.
// "options" can always be NULL for the defaults. Images can be as large as the largest texture of the GPU, normally 16384.

SINM_DEF sinm_gpu *
sinm_gpu_create(sinm_gpu_loader loader, const char **error);
// Loads the OpenGL functions and compiles the shaders. Returns NULL on failure
// "error" can be NULL. Otherwise it is set to the reason, or to NULL on success

SINM_DEF void
sinm_gpu_destroy(sinm_gpu *gpu);
// Frees everything, including textures that are kept between calls. "gpu" can be NULL

SINM_DEF const char *
sinm_gpu_error(const sinm_gpu *gpu);
// Why the last call failed, or an empty string if it worked. Valid until the next call

// These work like the functions of the same name in si_normalmap.h

SINM_DEF uint32_t *
sinm_gpu_normal_map(sinm_gpu *gpu, const uint32_t *in, int32_t w, int32_t h, const sinm_options *options);

SINM_DEF int
sinm_gpu_normal_map_buffer(sinm_gpu *gpu, const uint32_t *in, uint32_t *out, int32_t w, int32_t h, const sinm_options *options);

SINM_DEF int
sinm_gpu_normal_map_from_heights_buffer(sinm_gpu *gpu,
                                        const float *heights,
                                        uint32_t *out,
                                        int32_t w,
                                        int32_t h,
                                        const sinm_options *options);

SINM_DEF float *
sinm_gpu_normal_map_float(sinm_gpu *gpu, const uint32_t *in, int32_t w, int32_t h, const sinm_options *options);

SINM_DEF int
sinm_gpu_normal_map_float_buffer(sinm_gpu *gpu, const uint32_t *in, float *out, int32_t w, int32_t h, const sinm_options *options);

SINM_DEF int
sinm_gpu_normal_map_from_heights_float_buffer(sinm_gpu *gpu,
                                              const float *heights,
                                              float *out,
                                              int32_t w,
                                              int32_t h,
                                              const sinm_options *options);

// Writing to a texture is quicker, because nothing has to come back from the GPU. Set the heights once, and then make the normal
// map again whenever the options change. The functions above replace the heights.
//
// These work on the first level of your own 2D textures, and do not update mipmaps. The format of a texture decides what is in it:
//     GL_RGBA8                     The same colors as sinm_normal_map
//     GL_RGBA16                    (value + 1) * 32767.5, rounded
//     GL_RGBA16F and GL_RGBA32F    x, y and z from -1 to 1, like sinm_normal_map_float
// Alpha is always 1.

SINM_DEF int
sinm_gpu_set_image(sinm_gpu *gpu, const uint32_t *in, int32_t w, int32_t h, sinm_greyscale_type type);
// Copies an 8 bit image to the GPU and converts it to heights, for sinm_gpu_normal_map_texture

SINM_DEF int
sinm_gpu_set_heights(sinm_gpu *gpu, const float *heights, int32_t w, int32_t h);
// Copies float heights to the GPU for sinm_gpu_normal_map_texture

SINM_DEF int
sinm_gpu_normal_map_texture(sinm_gpu *gpu, uint32_t texture, const sinm_options *options);
// Makes a normal map in "texture", which must be the same size as the heights. Ignores the greyscale option

SINM_DEF int
sinm_gpu_blend_normal_maps_texture(sinm_gpu *gpu, uint32_t in1, uint32_t in2, uint32_t out);
// Same as sinm_blend_normal_maps_buffer but with textures. They must be the same size, but can have different formats
// "out" can be the same as either input

SINM_DEF int
sinm_gpu_composite_texture(sinm_gpu *gpu, uint32_t in1, uint32_t in2, uint32_t out);
// Same as sinm_composite_buffer but with textures, like sinm_gpu_blend_normal_maps_texture

SINM_DEF int
sinm_gpu_normalize_texture(sinm_gpu *gpu, uint32_t texture, float scale, int flipY);
// Same as sinm_normalize but with a texture

// The last three have no version for images in memory, because copying those to the GPU and back takes about as long as the whole
// job on the CPU. Use the ones in si_normalmap.h.

#ifdef __cplusplus
}
#endif

#endif // SI_NORMALMAP_GPU_H

#if defined(SI_NORMALMAP_GPU_IMPLEMENTATION) && !defined(SI_NORMALMAP_GPU_IMPLEMENTATION_DONE)
#define SI_NORMALMAP_GPU_IMPLEMENTATION_DONE

// This uses private code from si_normalmap.h, so it needs that implementation in the same file. The include works a second time,
// because the implementation is outside the include guard.
#ifndef SI_NORMALMAP_IMPLEMENTATION_DONE
#ifndef SI_NORMALMAP_IMPLEMENTATION
#define SI_NORMALMAP_IMPLEMENTATION
#endif
#include "si_normalmap.h"
#endif

#include <stddef.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifdef _WIN32
#define SINM__GL_API __stdcall
#else
#define SINM__GL_API
#endif

#define SINM__GL_TEXTURE_2D 0x0DE1
#define SINM__GL_TEXTURE_BINDING_2D 0x8069
#define SINM__GL_TEXTURE0 0x84C0
#define SINM__GL_ACTIVE_TEXTURE 0x84E0
#define SINM__GL_SAMPLER_BINDING 0x8919
#define SINM__GL_TEXTURE_WIDTH 0x1000
#define SINM__GL_TEXTURE_HEIGHT 0x1001
#define SINM__GL_TEXTURE_INTERNAL_FORMAT 0x1003
#define SINM__GL_TEXTURE_MAG_FILTER 0x2800
#define SINM__GL_TEXTURE_MIN_FILTER 0x2801
#define SINM__GL_NEAREST 0x2600
#define SINM__GL_MAX_TEXTURE_SIZE 0x0D33
#define SINM__GL_RED 0x1903
#define SINM__GL_RED_INTEGER 0x8D94
#define SINM__GL_RGB 0x1907
#define SINM__GL_RGBA 0x1908
#define SINM__GL_RGBA8 0x8058
#define SINM__GL_RGBA16 0x805B
#define SINM__GL_RGBA32F 0x8814
#define SINM__GL_RGBA16F 0x881A
#define SINM__GL_R32F 0x822E
#define SINM__GL_R32UI 0x8236
#define SINM__GL_FLOAT 0x1406
#define SINM__GL_UNSIGNED_INT 0x1405
#define SINM__GL_UNSIGNED_INT_8_8_8_8_REV 0x8367
#define SINM__GL_UNPACK_SWAP_BYTES 0x0CF0 // Followed by LSB_FIRST, ROW_LENGTH, SKIP_ROWS, SKIP_PIXELS and ALIGNMENT
#define SINM__GL_PACK_SWAP_BYTES 0x0D00   // Followed by the same ones
#define SINM__GL_PIXEL_PACK_BUFFER 0x88EB
#define SINM__GL_PIXEL_PACK_BUFFER_BINDING 0x88ED
#define SINM__GL_PIXEL_UNPACK_BUFFER 0x88EC
#define SINM__GL_PIXEL_UNPACK_BUFFER_BINDING 0x88EF
#define SINM__GL_IMAGE_BINDING_NAME 0x8F3A // Followed by LEVEL, LAYERED, LAYER and ACCESS
#define SINM__GL_IMAGE_BINDING_FORMAT 0x906E
#define SINM__GL_WRITE_ONLY 0x88B9
#define SINM__GL_ALL_BARRIER_BITS 0xFFFFFFFFu
#define SINM__GL_CURRENT_PROGRAM 0x8B8D
#define SINM__GL_COMPUTE_SHADER 0x91B9
#define SINM__GL_LINK_STATUS 0x8B82
#define SINM__GL_MAJOR_VERSION 0x821B
#define SINM__GL_MINOR_VERSION 0x821C
#define SINM__GL_OUT_OF_MEMORY 0x0505

// Every OpenGL function that this uses: the return type, the name without "gl" and the parameters
#define SINM__GL_FUNCTIONS(X)                                                                                                              \
    X(uint32_t, GetError, (void))                                                                                                          \
    X(void, GetIntegerv, (uint32_t name, int32_t *values))                                                                                 \
    X(void, GetIntegeri_v, (uint32_t name, uint32_t index, int32_t *values))                                                               \
    X(void, Flush, (void))                                                                                                                 \
    X(void, PixelStorei, (uint32_t name, int32_t value))                                                                                   \
    X(void, ActiveTexture, (uint32_t unit))                                                                                                \
    X(void, GenTextures, (int32_t count, uint32_t *textures))                                                                              \
    X(void, DeleteTextures, (int32_t count, const uint32_t *textures))                                                                     \
    X(void, BindTexture, (uint32_t target, uint32_t texture))                                                                              \
    X(void, GenSamplers, (int32_t count, uint32_t *samplers))                                                                              \
    X(void, DeleteSamplers, (int32_t count, const uint32_t *samplers))                                                                     \
    X(void, BindSampler, (uint32_t unit, uint32_t sampler))                                                                                \
    X(void, SamplerParameteri, (uint32_t sampler, uint32_t name, int32_t value))                                                           \
    X(void, TexStorage2D, (uint32_t target, int32_t levels, uint32_t format, int32_t w, int32_t h))                                        \
    X(void,                                                                                                                                \
      TexSubImage2D,                                                                                                                       \
      (uint32_t target, int32_t level, int32_t x, int32_t y, int32_t w, int32_t h, uint32_t format, uint32_t type, const void *pixels))    \
    X(void, GetTexImage, (uint32_t target, int32_t level, uint32_t format, uint32_t type, void *pixels))                                   \
    X(void, GetTexLevelParameteriv, (uint32_t target, int32_t level, uint32_t name, int32_t *values))                                      \
    X(void,                                                                                                                                \
      BindImageTexture,                                                                                                                    \
      (uint32_t unit, uint32_t texture, int32_t level, uint8_t layered, int32_t layer, uint32_t access, uint32_t format))                  \
    X(void, BindBuffer, (uint32_t target, uint32_t buffer))                                                                                \
    X(uint32_t, CreateShader, (uint32_t type))                                                                                             \
    X(void, ShaderSource, (uint32_t shader, int32_t count, const char *const *strings, const int32_t *lengths))                            \
    X(void, CompileShader, (uint32_t shader))                                                                                              \
    X(void, GetShaderInfoLog, (uint32_t shader, int32_t size, int32_t *length, char *log))                                                 \
    X(void, DeleteShader, (uint32_t shader))                                                                                               \
    X(uint32_t, CreateProgram, (void))                                                                                                     \
    X(void, AttachShader, (uint32_t program, uint32_t shader))                                                                             \
    X(void, LinkProgram, (uint32_t program))                                                                                               \
    X(void, GetProgramiv, (uint32_t program, uint32_t name, int32_t *values))                                                              \
    X(void, GetProgramInfoLog, (uint32_t program, int32_t size, int32_t *length, char *log))                                               \
    X(void, DeleteProgram, (uint32_t program))                                                                                             \
    X(void, UseProgram, (uint32_t program))                                                                                                \
    X(void, Uniform1i, (int32_t location, int32_t x))                                                                                      \
    X(void, Uniform1f, (int32_t location, float x))                                                                                        \
    X(void, Uniform2f, (int32_t location, float x, float y))                                                                               \
    X(void, Uniform3i, (int32_t location, int32_t x, int32_t y, int32_t z))                                                                \
    X(void, DispatchCompute, (uint32_t x, uint32_t y, uint32_t z))                                                                         \
    X(void, MemoryBarrier, (uint32_t barriers))

#define SINM__GL_TYPE(result, name, parameters) typedef result(SINM__GL_API *sinm__gl##name) parameters;
SINM__GL_FUNCTIONS(SINM__GL_TYPE)
#undef SINM__GL_TYPE

// The textures that are kept between calls
enum
{
    sinm__gpu_image,   // The 8 bit image, before it turns into heights
    sinm__gpu_heights, // The heights before the blur
    sinm__gpu_temp,    // Between the two directions of the blur
    sinm__gpu_blurred, // The heights after the blur
    sinm__gpu_output,  // The result, when it goes to memory or replaces one of the inputs
    sinm__gpu_texture_count,
};

// How a texture stores normals. The numbers are the same in the shaders
enum
{
    sinm__gpu_8_bit,
    sinm__gpu_16_bit,
    sinm__gpu_float,
};

// The modes of the combine shader
enum
{
    sinm__gpu_blend,
    sinm__gpu_average,
    sinm__gpu_normalize,
    sinm__gpu_copy,
};

typedef struct
{
    uint32_t name;
    uint32_t format;
    int32_t w, h;
} sinm__gpu_texture;

struct sinm_gpu
{
    // With a prefix, because windows.h and OpenGL loaders have macros with the plain names
#define SINM__GL_MEMBER(result, name, parameters) sinm__gl##name gl_##name;
    SINM__GL_FUNCTIONS(SINM__GL_MEMBER)
#undef SINM__GL_MEMBER

    uint32_t convertProgram;
    uint32_t blurProgram;
    uint32_t normalsProgram;
    uint32_t combineProgram;
    uint32_t sampler;
    sinm__gpu_texture textures[sinm__gpu_texture_count];
    int32_t maxTextureSize;
    int hasHeights;
    char error[1024];
};

// NOTE: the shaders are lists of lines, because compilers limit the length of a string.

// clang-format off
static const char *const sinm__convert_shader[] = {
    "#version 430 core\n",
    "layout(local_size_x = 8, local_size_y = 8) in;\n",
    "layout(binding = 0) uniform usampler2D image;\n",
    "layout(binding = 0, r32f) writeonly uniform image2D result;\n",
    "layout(location = 0) uniform int greyscale; // In the order of sinm_greyscale_type\n",
    "void main() {\n",
    "    ivec2 pixel = ivec2(gl_GlobalInvocationID.xy);\n",
    "    if (any(greaterThanEqual(pixel, textureSize(image, 0)))) return;\n",
    "    uint c = texelFetch(image, pixel, 0).r;\n",
    "    vec3 color = vec3(c & 255u, (c >> 8) & 255u, (c >> 16) & 255u);\n",
    "    precise float height = color.r * (1.0 / 255.0);\n",
    "    if (greyscale == 1) {\n",
    "        float high = max(max(color.r, color.g), color.b);\n",
    "        float low = min(min(color.r, color.g), color.b);\n",
    "        height = (high + low) * (1.0 / 510.0);\n",
    "    }\n",
    "    if (greyscale == 2) height = (color.r + color.g + color.b) * (1.0 / 765.0);\n",
    "    if (greyscale == 3) height = (0.21 * color.r + (0.72 * color.g + 0.07 * color.b)) * (1.0 / 255.0);\n",
    "    imageStore(result, pixel, vec4(height));\n",
    "}\n",
};
// clang-format on

// clang-format off
static const char *const sinm__blur_shader[] = {
    "#version 430 core\n",
    "// One invocation walks a part of a row or column with a running sum. The sum is two floats, \"sum\" and the small part that it\n",
    "// cannot hold, because not every GPU has fast doubles.\n",
    "layout(local_size_x = 64) in;\n",
    "layout(binding = 0) uniform sampler2D heights;\n",
    "layout(binding = 0, r32f) writeonly uniform image2D result;\n",
    "layout(location = 0) uniform int firstLine;\n",
    "layout(location = 1) uniform int radius;\n",
    "layout(location = 2) uniform int vertical;\n",
    "layout(location = 3) uniform int wrapEdge;\n",
    "layout(location = 4) uniform int partLength;\n",
    "precise float sum = 0.0;\n",
    "precise float rest = 0.0;\n",
    "float heightAt(int i, int line, int count) {\n",
    "    // \"i\" is at most one image size outside of the image\n",
    "    if (wrapEdge != 0) i = i < 0 ? i + count : i >= count ? i - count : i;\n",
    "    else i = clamp(i, 0, count - 1);\n",
    "    return texelFetch(heights, vertical != 0 ? ivec2(line, i) : ivec2(i, line), 0).r;\n",
    "}\n",
    "void add(float value) {\n",
    "    precise float next = sum + value;\n",
    "    precise float added = next - sum;\n",
    "    precise float lost = (sum - (next - added)) + (value - added);\n",
    "    rest += lost;\n",
    "    precise float total = next + rest;\n",
    "    rest = rest - (total - next);\n",
    "    sum = total;\n",
    "}\n",
    "void main() {\n",
    "    ivec2 size = textureSize(heights, 0);\n",
    "    int line = firstLine + int(gl_GlobalInvocationID.x);\n",
    "    int count = vertical != 0 ? size.y : size.x;\n",
    "    int start = int(gl_GlobalInvocationID.y) * partLength;\n",
    "    int end = min(start + partLength, count);\n",
    "    if (line >= (vertical != 0 ? size.x : size.y)) return;\n",
    "    // Start with the box centered one pixel before the part\n",
    "    for (int i = start - radius - 1; i < start + radius; ++i) add(heightAt(i, line, count));\n",
    "    for (int i = start; i < end; ++i) {\n",
    "        add(heightAt(i + radius, line, count));\n",
    "        add(-heightAt(i - radius - 1, line, count));\n",
    "        float height = (sum + rest) * (1.0 / float(radius * 2 + 1));\n",
    "        imageStore(result, vertical != 0 ? ivec2(line, i) : ivec2(i, line), vec4(height));\n",
    "    }\n",
    "}\n",
};
// clang-format on

// clang-format off
static const char *const sinm__normals_shader[] = {
    "#version 430 core\n",
    "layout(local_size_x = 8, local_size_y = 8) in;\n",
    "layout(binding = 0) uniform sampler2D heights;\n",
    "layout(binding = 0) writeonly uniform image2D result;\n",
    "layout(location = 0) uniform int firstRow;\n",
    "layout(location = 1) uniform int wrapEdge;\n",
    "layout(location = 2) uniform int encoding;\n",
    "layout(location = 3) uniform float scale;\n",
    "layout(location = 4) uniform float yDir;\n",
    "layout(location = 5) uniform float side;   // Weight of the outer two rows or columns of the 3x3 kernel\n",
    "layout(location = 6) uniform float middle; // Weight of the center one\n",
    "\n",
    "// Encodings: 0 is 8 bit, 1 is 16 bit and 2 is float\n",
    "vec4 encode(vec3 v, int encoding) {\n",
    "    // Rounds like the CPU version, instead of leaving it to the GPU\n",
    "    if (encoding == 0) return vec4(floor((1.0 + v) * 127.0 + 0.5) / 255.0, 1.0);\n",
    "    if (encoding == 1) return vec4(floor((1.0 + v) * 32767.5 + 0.5) / 65535.0, 1.0);\n",
    "    return vec4(v, 1.0);\n",
    "}\n",
    "\n",
    "float heightAt(int x, int y) { return texelFetch(heights, ivec2(x, y), 0).r; }\n",
    "\n",
    "void main() {\n",
    "    ivec2 size = textureSize(heights, 0);\n",
    "    ivec2 pixel = ivec2(gl_GlobalInvocationID.xy) + ivec2(0, firstRow);\n",
    "    if (any(greaterThanEqual(pixel, size))) return;\n",
    "    ivec2 before = pixel - 1;\n",
    "    ivec2 after = pixel + 1;\n",
    "    if (before.x < 0) before.x = wrapEdge != 0 ? size.x - 1 : 0;\n",
    "    if (before.y < 0) before.y = wrapEdge != 0 ? size.y - 1 : 0;\n",
    "    if (after.x >= size.x) after.x = wrapEdge != 0 ? 0 : size.x - 1;\n",
    "    if (after.y >= size.y) after.y = wrapEdge != 0 ? 0 : size.y - 1;\n",
    "\n",
    "    float topLeft = heightAt(before.x, before.y);\n",
    "    float topRight = heightAt(after.x, before.y);\n",
    "    float bottomLeft = heightAt(before.x, after.y);\n",
    "    float bottomRight = heightAt(after.x, after.y);\n",
    "\n",
    "    // \"precise\" keeps both sides rounded in the same way, so that flat areas stay flat with any scale\n",
    "    precise float left = (topLeft + bottomLeft) * side + heightAt(before.x, pixel.y) * middle;\n",
    "    precise float right = (topRight + bottomRight) * side + heightAt(after.x, pixel.y) * middle;\n",
    "    precise float top = (topLeft + topRight) * side + heightAt(pixel.x, before.y) * middle;\n",
    "    precise float bottom = (bottomLeft + bottomRight) * side + heightAt(pixel.x, after.y) * middle;\n",
    "\n",
    "    // A normal leans away from the higher side\n",
    "    precise float x = (left - right) * scale;\n",
    "    precise float y = (top - bottom) * scale * yDir;\n",
    "    vec3 normal = vec3(x, y, 1.0) * (1.0 / sqrt(x * x + y * y + 1.0));\n",
    "    imageStore(result, pixel, encode(normal, encoding));\n",
    "}\n",
};
// clang-format on

// clang-format off
static const char *const sinm__combine_shader[] = {
    "#version 430 core\n",
    "layout(local_size_x = 8, local_size_y = 8) in;\n",
    "layout(binding = 0) uniform sampler2D first;\n",
    "layout(binding = 1) uniform sampler2D second;\n",
    "layout(binding = 0) writeonly uniform image2D result;\n",
    "layout(location = 0) uniform int mode; // 0 blends, 1 averages, 2 normalizes \"first\" and 3 copies it\n",
    "layout(location = 1) uniform ivec3 encodings; // Of \"first\", \"second\" and \"result\"\n",
    "layout(location = 2) uniform vec2 scale;\n",
    "\n",
    "// Encodings: 0 is 8 bit, 1 is 16 bit and 2 is float\n",
    "vec4 encode(vec3 v, int encoding) {\n",
    "    // Rounds like the CPU version, instead of leaving it to the GPU\n",
    "    if (encoding == 0) return vec4(floor((1.0 + v) * 127.0 + 0.5) / 255.0, 1.0);\n",
    "    if (encoding == 1) return vec4(floor((1.0 + v) * 32767.5 + 0.5) / 65535.0, 1.0);\n",
    "    return vec4(v, 1.0);\n",
    "}\n",
    "\n",
    "vec3 decode(vec4 c, int encoding) {\n",
    "    if (encoding == 0) return (floor(c.rgb * 255.0 + 0.5) - 127.0) / 127.0;\n",
    "    if (encoding == 1) return c.rgb * 2.0 - 1.0;\n",
    "    return c.rgb;\n",
    "}\n",
    "\n",
    "// The slopes of a normal are x / z and y / z. A z of 0 would be infinitely steep, so it is raised to half of the smallest\n",
    "// step above it\n",
    "vec2 slopes(vec3 v, int encoding) {\n",
    "    float smallest = encoding == 0 ? 0.5 / 127.0 : encoding == 1 ? 0.5 / 32767.5 : 1e-6;\n",
    "    return v.xy / max(v.z, smallest);\n",
    "}\n",
    "\n",
    "void main() {\n",
    "    ivec2 pixel = ivec2(gl_GlobalInvocationID.xy);\n",
    "    if (any(greaterThanEqual(pixel, textureSize(first, 0)))) return;\n",
    "    vec4 color = texelFetch(first, pixel, 0);\n",
    "    if (mode == 3) {\n",
    "        imageStore(result, pixel, color);\n",
    "        return;\n",
    "    }\n",
    "\n",
    "    vec3 a = decode(color, encodings.x);\n",
    "    vec3 v;\n",
    "    if (mode == 2) {\n",
    "        v = vec3(a.xy * scale, a.z);\n",
    "        float size = length(v);\n",
    "        v = size > 1e-6 ? v / size : vec3(0.0);\n",
    "    } else {\n",
    "        vec3 b = decode(texelFetch(second, pixel, 0), encodings.y);\n",
    "        v = mode == 0 ? normalize(vec3(slopes(a, encodings.x) + slopes(b, encodings.y), 1.0)) : (a + b) * 0.5;\n",
    "        // The CPU version rounds an average down\n",
    "        if (mode == 1 && encodings.z == 0) v -= 0.49 / 127.0;\n",
    "    }\n",
    "    imageStore(result, pixel, encode(v, encodings.z));\n",
    "}\n",
};
// clang-format on

static int
sinm__gpu_fail(sinm_gpu *gpu, const char *reason)
{
    snprintf(gpu->error, sizeof(gpu->error), "%s", reason);
    return 0;
}

// Limited, because a lost context can return errors forever
static void
sinm__gpu_clear_errors(sinm_gpu *gpu)
{
    for (int32_t i = 0; i < 32 && gpu->gl_GetError(); ++i) {
    }
}

static int
sinm__gpu_check(sinm_gpu *gpu)
{
    uint32_t error = gpu->gl_GetError();
    if (!error) {
        return 1;
    }
    sinm__gpu_clear_errors(gpu);
    if (error == SINM__GL_OUT_OF_MEMORY) {
        return sinm__gpu_fail(gpu, "Out of GPU memory");
    }
    snprintf(gpu->error, sizeof(gpu->error), "OpenGL error 0x%04X", (unsigned int)error);
    return 0;
}

// The OpenGL state that belongs to the caller
typedef struct
{
    int32_t program;
    int32_t activeTexture;
    int32_t textures[2];
    int32_t samplers[2];
    int32_t image[6]; // The name, level, layered, layer, access and format
    int32_t packBuffer;
    int32_t unpackBuffer;
    int32_t pack[6];
    int32_t unpack[6];
} sinm__gpu_state;

static void
sinm__gpu_begin(sinm_gpu *gpu, sinm__gpu_state *state)
{
    gpu->error[0] = 0;
    sinm__gpu_clear_errors(gpu);

    memset(state, 0, sizeof(*state));
    gpu->gl_GetIntegerv(SINM__GL_CURRENT_PROGRAM, &state->program);
    gpu->gl_GetIntegerv(SINM__GL_ACTIVE_TEXTURE, &state->activeTexture);
    for (int32_t i = 1; i >= 0; --i) { // Ends with the first one active
        gpu->gl_ActiveTexture(SINM__GL_TEXTURE0 + (uint32_t)i);
        gpu->gl_GetIntegerv(SINM__GL_TEXTURE_BINDING_2D, &state->textures[i]);
        gpu->gl_GetIntegerv(SINM__GL_SAMPLER_BINDING, &state->samplers[i]);
        // Without this, textures that have no mipmaps yet could not be read
        gpu->gl_BindSampler((uint32_t)i, gpu->sampler);
    }
    for (uint32_t i = 0; i < 5; ++i) {
        gpu->gl_GetIntegeri_v(SINM__GL_IMAGE_BINDING_NAME + i, 0, &state->image[i]);
    }
    gpu->gl_GetIntegeri_v(SINM__GL_IMAGE_BINDING_FORMAT, 0, &state->image[5]);

    gpu->gl_GetIntegerv(SINM__GL_PIXEL_PACK_BUFFER_BINDING, &state->packBuffer);
    gpu->gl_GetIntegerv(SINM__GL_PIXEL_UNPACK_BUFFER_BINDING, &state->unpackBuffer);
    gpu->gl_BindBuffer(SINM__GL_PIXEL_PACK_BUFFER, 0);
    gpu->gl_BindBuffer(SINM__GL_PIXEL_UNPACK_BUFFER, 0);
    for (uint32_t i = 0; i < 6; ++i) {
        gpu->gl_GetIntegerv(SINM__GL_PACK_SWAP_BYTES + i, &state->pack[i]);
        gpu->gl_GetIntegerv(SINM__GL_UNPACK_SWAP_BYTES + i, &state->unpack[i]);
        gpu->gl_PixelStorei(SINM__GL_PACK_SWAP_BYTES + i, i == 5 ? 4 : 0);
        gpu->gl_PixelStorei(SINM__GL_UNPACK_SWAP_BYTES + i, i == 5 ? 4 : 0);
    }
}

static void
sinm__gpu_end(sinm_gpu *gpu, const sinm__gpu_state *state)
{
    for (uint32_t i = 0; i < 6; ++i) {
        gpu->gl_PixelStorei(SINM__GL_PACK_SWAP_BYTES + i, state->pack[i]);
        gpu->gl_PixelStorei(SINM__GL_UNPACK_SWAP_BYTES + i, state->unpack[i]);
    }
    gpu->gl_BindBuffer(SINM__GL_PIXEL_PACK_BUFFER, (uint32_t)state->packBuffer);
    gpu->gl_BindBuffer(SINM__GL_PIXEL_UNPACK_BUFFER, (uint32_t)state->unpackBuffer);

    gpu->gl_BindImageTexture(0,
                             (uint32_t)state->image[0],
                             state->image[1],
                             (uint8_t)(state->image[2] != 0),
                             state->image[3],
                             (uint32_t)state->image[4],
                             (uint32_t)state->image[5]);
    for (uint32_t i = 0; i < 2; ++i) {
        gpu->gl_ActiveTexture(SINM__GL_TEXTURE0 + i);
        gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, (uint32_t)state->textures[i]);
        gpu->gl_BindSampler(i, (uint32_t)state->samplers[i]);
    }
    gpu->gl_ActiveTexture((uint32_t)state->activeTexture);
    gpu->gl_UseProgram((uint32_t)state->program);
}

static uint32_t
sinm__gpu_compile(sinm_gpu *gpu, const char *const *lines, int32_t lineCount)
{
    uint32_t shader = gpu->gl_CreateShader(SINM__GL_COMPUTE_SHADER);
    uint32_t program = gpu->gl_CreateProgram();
    gpu->gl_ShaderSource(shader, lineCount, lines, NULL);
    gpu->gl_CompileShader(shader);
    gpu->gl_AttachShader(program, shader);
    gpu->gl_LinkProgram(program);

    int32_t linked = 0;
    gpu->gl_GetProgramiv(program, SINM__GL_LINK_STATUS, &linked);
    if (!linked) {
        char log[900] = "";
        gpu->gl_GetShaderInfoLog(shader, sizeof(log), NULL, log);
        if (!log[0]) {
            gpu->gl_GetProgramInfoLog(program, sizeof(log), NULL, log);
        }
        snprintf(gpu->error, sizeof(gpu->error), "Could not compile a shader: %s", log);
        gpu->gl_DeleteProgram(program);
        program = 0;
    }
    gpu->gl_DeleteShader(shader);
    return program;
}

static int
sinm__gpu_valid_size(sinm_gpu *gpu, int32_t w, int32_t h, size_t bytesPerPixel)
{
    if (!sinm__valid_size(w, h, bytesPerPixel)) {
        return sinm__gpu_fail(gpu, "The size is not valid");
    }
    if (w > gpu->maxTextureSize || h > gpu->maxTextureSize) {
        snprintf(gpu->error,
                 sizeof(gpu->error),
                 "%dx%d is larger than the largest texture of this GPU, which is %dx%d",
                 (int)w,
                 (int)h,
                 (int)gpu->maxTextureSize,
                 (int)gpu->maxTextureSize);
        return 0;
    }
    return 1;
}

// Makes one of the kept textures fit, and leaves it bound. The contents are undefined if the size or the format changed.
static int
sinm__gpu_resize(sinm_gpu *gpu, int32_t which, uint32_t format, int32_t w, int32_t h)
{
    sinm__gpu_texture *texture = &gpu->textures[which];
    if (texture->name && texture->format == format && texture->w == w && texture->h == h) {
        gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, texture->name);
        return 1;
    }
    gpu->gl_DeleteTextures(1, &texture->name);
    memset(texture, 0, sizeof(*texture));
    gpu->gl_GenTextures(1, &texture->name);
    gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, texture->name);
    gpu->gl_TexStorage2D(SINM__GL_TEXTURE_2D, 1, format, w, h);
    if (!sinm__gpu_check(gpu)) {
        gpu->gl_DeleteTextures(1, &texture->name);
        texture->name = 0;
        return 0;
    }
    texture->format = format;
    texture->w = w;
    texture->h = h;
    return 1;
}

// Looks up a texture of the caller. Returns 0 if it cannot hold normals
static int
sinm__gpu_find_texture(sinm_gpu *gpu, uint32_t name, sinm__gpu_texture *texture)
{
    int32_t format = 0;
    memset(texture, 0, sizeof(*texture));
    gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, name);
    gpu->gl_GetTexLevelParameteriv(SINM__GL_TEXTURE_2D, 0, SINM__GL_TEXTURE_WIDTH, &texture->w);
    gpu->gl_GetTexLevelParameteriv(SINM__GL_TEXTURE_2D, 0, SINM__GL_TEXTURE_HEIGHT, &texture->h);
    gpu->gl_GetTexLevelParameteriv(SINM__GL_TEXTURE_2D, 0, SINM__GL_TEXTURE_INTERNAL_FORMAT, &format);
    texture->name = name;
    texture->format = (uint32_t)format;
    if (gpu->gl_GetError() || !name || texture->w <= 0 || texture->h <= 0 ||
        (format != SINM__GL_RGBA8 && format != SINM__GL_RGBA16 && format != SINM__GL_RGBA16F && format != SINM__GL_RGBA32F)) {
        sinm__gpu_clear_errors(gpu);
        return sinm__gpu_fail(gpu, "A texture must be a 2D texture with the format GL_RGBA8, GL_RGBA16, GL_RGBA16F or GL_RGBA32F");
    }
    return 1;
}

static int32_t
sinm__gpu_encoding(const sinm__gpu_texture *texture)
{
    return texture->format == SINM__GL_RGBA8 ? sinm__gpu_8_bit : texture->format == SINM__GL_RGBA16 ? sinm__gpu_16_bit : sinm__gpu_float;
}

static void
sinm__gpu_bind_result(sinm_gpu *gpu, const sinm__gpu_texture *texture)
{
    gpu->gl_BindImageTexture(0, texture->name, 0, 0, 0, SINM__GL_WRITE_ONLY, texture->format);
}

static int
sinm__gpu_upload_heights(sinm_gpu *gpu, const float *heights, int32_t w, int32_t h)
{
    gpu->hasHeights = 0;
    if (!sinm__gpu_valid_size(gpu, w, h, sizeof(float)) || !sinm__gpu_resize(gpu, sinm__gpu_heights, SINM__GL_R32F, w, h)) {
        return 0;
    }
    gpu->gl_TexSubImage2D(SINM__GL_TEXTURE_2D, 0, 0, 0, w, h, SINM__GL_RED, SINM__GL_FLOAT, heights);
    gpu->hasHeights = sinm__gpu_check(gpu);
    return gpu->hasHeights;
}

// Does the same as sinm_height_map_buffer
static int
sinm__gpu_upload_image(sinm_gpu *gpu, const uint32_t *in, int32_t w, int32_t h, sinm_greyscale_type type)
{
    gpu->hasHeights = 0;
    if ((int)type < 0 || type >= sinm_greyscale_count) {
        return sinm__gpu_fail(gpu, "The greyscale type is not valid");
    }
    if (!sinm__gpu_valid_size(gpu, w, h, sizeof(uint32_t)) || !sinm__gpu_resize(gpu, sinm__gpu_heights, SINM__GL_R32F, w, h) ||
        !sinm__gpu_resize(gpu, sinm__gpu_image, SINM__GL_R32UI, w, h)) {
        return 0;
    }
    gpu->gl_TexSubImage2D(SINM__GL_TEXTURE_2D, 0, 0, 0, w, h, SINM__GL_RED_INTEGER, SINM__GL_UNSIGNED_INT, in);
    gpu->gl_UseProgram(gpu->convertProgram);
    gpu->gl_Uniform1i(0, (int32_t)type);
    sinm__gpu_bind_result(gpu, &gpu->textures[sinm__gpu_heights]);
    gpu->gl_DispatchCompute((uint32_t)(w + 7) / 8, (uint32_t)(h + 7) / 8, 1);
    gpu->gl_MemoryBarrier(SINM__GL_ALL_BARRIER_BITS);
    gpu->hasHeights = sinm__gpu_check(gpu);
    return gpu->hasHeights;
}

// NOTE: Windows resets a GPU that is busy with one task for two seconds, so the work is split into tasks of about this many
// texture reads. That takes a few milliseconds on a fast GPU. The test program makes it smaller, to split small images too.
#ifndef SINM__GPU_TASK_SIZE
#define SINM__GPU_TASK_SIZE (1 << 28)
#endif

// How many rows or columns to do in one task. A multiple of "group"
static int32_t
sinm__gpu_task_lines(double readsPerLine, int32_t group)
{
    double groups = floor(SINM__GPU_TASK_SIZE / readsPerLine / group);
    return (int32_t)sinm__min(sinm__max(groups, 1.0), 1024.0 * 1024.0) * group;
}

// Does the same as sinm_blur_height_map. "which" is set to the texture that holds the result.
static int
sinm__gpu_blur(sinm_gpu *gpu, int32_t w, int32_t h, float radius, sinm_edge_mode edge, int32_t *which)
{
    *which = sinm__gpu_heights;
    if (!(radius >= 1.0f)) {
        return 1;
    }
    radius = sinm__min((float)(sinm__min(w, h) / 2), radius);
    int32_t boxes[3];
    sinm__generate_gaussian_box(boxes, 3, radius);
    int32_t maxBoxRadius = (sinm__min(w, h) - 1) / 2;

    for (int32_t i = 0; i < 3; ++i) {
        int32_t boxRadius = sinm__min(boxes[i], maxBoxRadius);
        if (boxRadius <= 0) {
            continue;
        }
        if (!sinm__gpu_resize(gpu, sinm__gpu_temp, SINM__GL_R32F, w, h) || !sinm__gpu_resize(gpu, sinm__gpu_blurred, SINM__GL_R32F, w, h)) {
            return 0;
        }

        // Every line is split into parts that are done at the same time. Each one starts by reading a whole box, so shorter
        // parts read more, but keep more of the GPU busy.
        int32_t partLength = sinm__max(128, boxRadius * 2);
        gpu->gl_UseProgram(gpu->blurProgram);
        gpu->gl_Uniform1i(1, boxRadius);
        gpu->gl_Uniform1i(3, edge == sinm_edge_wrap);
        gpu->gl_Uniform1i(4, partLength);
        for (int32_t vertical = 0; vertical < 2; ++vertical) {
            int32_t from = vertical ? sinm__gpu_temp : *which;
            int32_t to = vertical ? sinm__gpu_blurred : sinm__gpu_temp;
            int32_t lines = vertical ? w : h;
            int32_t length = vertical ? h : w;
            int32_t parts = (length + partLength - 1) / partLength;
            gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, gpu->textures[from].name);
            sinm__gpu_bind_result(gpu, &gpu->textures[to]);
            gpu->gl_Uniform1i(2, vertical);

            int32_t taskLines = sinm__gpu_task_lines(3.0 * length + 2.0 * boxRadius * parts, 64);
            for (int32_t line = 0; line < lines; line += taskLines) {
                int32_t count = sinm__min(taskLines, lines - line);
                gpu->gl_Uniform1i(0, line);
                gpu->gl_DispatchCompute((uint32_t)(count + 63) / 64, (uint32_t)parts, 1);
                gpu->gl_Flush(); // Ends the task
            }
            gpu->gl_MemoryBarrier(SINM__GL_ALL_BARRIER_BITS);
        }
        *which = sinm__gpu_blurred;
    }
    return sinm__gpu_check(gpu);
}

// Turns the heights that are on the GPU into normals. "texture" has to be the same size.
static int
sinm__gpu_make_normals(sinm_gpu *gpu, const sinm__gpu_texture *texture, const sinm_options *options)
{
    int32_t w = texture->w;
    int32_t h = texture->h;
    int32_t heights;
    sinm__normal_params params;
    if (!sinm__get_normal_params(&params, options)) {
        return sinm__gpu_fail(gpu, "The kernel is not valid");
    }
    if (!sinm__gpu_blur(gpu, w, h, options->blurRadius, options->edge, &heights)) {
        return 0;
    }

    gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, gpu->textures[heights].name);
    sinm__gpu_bind_result(gpu, texture);
    gpu->gl_UseProgram(gpu->normalsProgram);
    gpu->gl_Uniform1i(1, params.edge == sinm_edge_wrap);
    gpu->gl_Uniform1i(2, sinm__gpu_encoding(texture));
    gpu->gl_Uniform1f(3, params.scale);
    gpu->gl_Uniform1f(4, params.yDir);
    gpu->gl_Uniform1f(5, params.side);
    gpu->gl_Uniform1f(6, params.middle);

    int32_t taskRows = sinm__gpu_task_lines(9.0 * w, 8);
    for (int32_t y = 0; y < h; y += taskRows) {
        int32_t rows = sinm__min(taskRows, h - y);
        gpu->gl_Uniform1i(0, y);
        gpu->gl_DispatchCompute((uint32_t)(w + 7) / 8, (uint32_t)(rows + 7) / 8, 1);
        gpu->gl_Flush(); // Ends the task
    }
    gpu->gl_MemoryBarrier(SINM__GL_ALL_BARRIER_BITS);
    return sinm__gpu_check(gpu);
}

// Reads from "in", or from "heights" when "in" is NULL. Writes to "vectors" as 3 floats per pixel, or to "colors" when "vectors"
// is NULL.
static int
sinm__gpu_normal_map_to_memory(sinm_gpu *gpu,
                               const uint32_t *in,
                               const float *heights,
                               uint32_t *colors,
                               float *vectors,
                               int32_t w,
                               int32_t h,
                               const sinm_options *options)
{
    sinm_options defaults = sinm_default_options();
    if (!options) {
        options = &defaults;
    }
    if (!sinm__gpu_valid_size(gpu, w, h, vectors ? sizeof(float) * 3 : sizeof(uint32_t))) {
        return 0;
    }

    sinm__gpu_state state;
    sinm__gpu_begin(gpu, &state);
    int result = in ? sinm__gpu_upload_image(gpu, in, w, h, options->greyscale) : sinm__gpu_upload_heights(gpu, heights, w, h);
    result = result && sinm__gpu_resize(gpu, sinm__gpu_output, vectors ? SINM__GL_RGBA32F : SINM__GL_RGBA8, w, h) &&
             sinm__gpu_make_normals(gpu, &gpu->textures[sinm__gpu_output], options);
    if (result) {
        gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, gpu->textures[sinm__gpu_output].name);
        if (vectors) {
            gpu->gl_GetTexImage(SINM__GL_TEXTURE_2D, 0, SINM__GL_RGB, SINM__GL_FLOAT, vectors);
        } else {
            gpu->gl_GetTexImage(SINM__GL_TEXTURE_2D, 0, SINM__GL_RGBA, SINM__GL_UNSIGNED_INT_8_8_8_8_REV, colors);
        }
        result = sinm__gpu_check(gpu);
    }
    sinm__gpu_end(gpu, &state);
    return result;
}

SINM_DEF int
sinm_gpu_normal_map_buffer(sinm_gpu *gpu, const uint32_t *in, uint32_t *out, int32_t w, int32_t h, const sinm_options *options)
{
    return sinm__gpu_normal_map_to_memory(gpu, in, NULL, out, NULL, w, h, options);
}

SINM_DEF int
sinm_gpu_normal_map_from_heights_buffer(sinm_gpu *gpu,
                                        const float *heights,
                                        uint32_t *out,
                                        int32_t w,
                                        int32_t h,
                                        const sinm_options *options)
{
    return sinm__gpu_normal_map_to_memory(gpu, NULL, heights, out, NULL, w, h, options);
}

SINM_DEF int
sinm_gpu_normal_map_float_buffer(sinm_gpu *gpu, const uint32_t *in, float *out, int32_t w, int32_t h, const sinm_options *options)
{
    return sinm__gpu_normal_map_to_memory(gpu, in, NULL, NULL, out, w, h, options);
}

SINM_DEF int
sinm_gpu_normal_map_from_heights_float_buffer(sinm_gpu *gpu,
                                              const float *heights,
                                              float *out,
                                              int32_t w,
                                              int32_t h,
                                              const sinm_options *options)
{
    return sinm__gpu_normal_map_to_memory(gpu, NULL, heights, NULL, out, w, h, options);
}

SINM_DEF uint32_t *
sinm_gpu_normal_map(sinm_gpu *gpu, const uint32_t *in, int32_t w, int32_t h, const sinm_options *options)
{
    if (!sinm__gpu_valid_size(gpu, w, h, sizeof(uint32_t))) {
        return NULL;
    }
    uint32_t *result = (uint32_t *)SINM_MALLOC((size_t)w * h * sizeof(uint32_t));
    if (!result) {
        sinm__gpu_fail(gpu, "Out of memory");
        return NULL;
    }
    if (!sinm_gpu_normal_map_buffer(gpu, in, result, w, h, options)) {
        SINM_FREE(result);
        return NULL;
    }
    return result;
}

SINM_DEF float *
sinm_gpu_normal_map_float(sinm_gpu *gpu, const uint32_t *in, int32_t w, int32_t h, const sinm_options *options)
{
    if (!sinm__gpu_valid_size(gpu, w, h, sizeof(float) * 3)) {
        return NULL;
    }
    float *result = (float *)SINM_MALLOC((size_t)w * h * 3 * sizeof(float));
    if (!result) {
        sinm__gpu_fail(gpu, "Out of memory");
        return NULL;
    }
    if (!sinm_gpu_normal_map_float_buffer(gpu, in, result, w, h, options)) {
        SINM_FREE(result);
        return NULL;
    }
    return result;
}

SINM_DEF int
sinm_gpu_set_image(sinm_gpu *gpu, const uint32_t *in, int32_t w, int32_t h, sinm_greyscale_type type)
{
    sinm__gpu_state state;
    sinm__gpu_begin(gpu, &state);
    int result = sinm__gpu_upload_image(gpu, in, w, h, type);
    sinm__gpu_end(gpu, &state);
    return result;
}

SINM_DEF int
sinm_gpu_set_heights(sinm_gpu *gpu, const float *heights, int32_t w, int32_t h)
{
    sinm__gpu_state state;
    sinm__gpu_begin(gpu, &state);
    int result = sinm__gpu_upload_heights(gpu, heights, w, h);
    sinm__gpu_end(gpu, &state);
    return result;
}

SINM_DEF int
sinm_gpu_normal_map_texture(sinm_gpu *gpu, uint32_t texture, const sinm_options *options)
{
    sinm_options defaults = sinm_default_options();
    if (!options) {
        options = &defaults;
    }
    if (!gpu->hasHeights) {
        return sinm__gpu_fail(gpu, "Call sinm_gpu_set_image or sinm_gpu_set_heights first");
    }

    sinm__gpu_state state;
    sinm__gpu_begin(gpu, &state);
    const sinm__gpu_texture *heights = &gpu->textures[sinm__gpu_heights];
    sinm__gpu_texture found;
    int result = sinm__gpu_find_texture(gpu, texture, &found);
    if (result && (found.w != heights->w || found.h != heights->h)) {
        result = sinm__gpu_fail(gpu, "The texture must be the same size as the heights");
    }
    result = result && sinm__gpu_make_normals(gpu, &found, options);
    sinm__gpu_end(gpu, &state);
    return result;
}

static int
sinm__gpu_combine(sinm_gpu *gpu, uint32_t in1, uint32_t in2, uint32_t out, int32_t mode, float scaleX, float scaleY)
{
    sinm__gpu_state state;
    sinm__gpu_begin(gpu, &state);
    sinm__gpu_texture a, b, result;
    int ok = sinm__gpu_find_texture(gpu, in1, &a) && sinm__gpu_find_texture(gpu, in2, &b) && sinm__gpu_find_texture(gpu, out, &result);
    if (ok && (a.w != b.w || a.h != b.h || a.w != result.w || a.h != result.h)) {
        ok = sinm__gpu_fail(gpu, "The textures must be the same size");
    }

    // A shader cannot safely read and write the same texture, so this goes through another one
    sinm__gpu_texture target = result;
    int inPlace = out == in1 || out == in2;
    if (ok && inPlace) {
        ok = sinm__gpu_resize(gpu, sinm__gpu_output, result.format, result.w, result.h);
        target = gpu->textures[sinm__gpu_output];
    }
    if (ok) {
        uint32_t groupsX = (uint32_t)(result.w + 7) / 8;
        uint32_t groupsY = (uint32_t)(result.h + 7) / 8;
        gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, in1);
        gpu->gl_ActiveTexture(SINM__GL_TEXTURE0 + 1);
        gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, in2);
        gpu->gl_ActiveTexture(SINM__GL_TEXTURE0);
        sinm__gpu_bind_result(gpu, &target);
        gpu->gl_UseProgram(gpu->combineProgram);
        gpu->gl_Uniform1i(0, mode);
        gpu->gl_Uniform3i(1, sinm__gpu_encoding(&a), sinm__gpu_encoding(&b), sinm__gpu_encoding(&result));
        gpu->gl_Uniform2f(2, scaleX, scaleY);
        gpu->gl_DispatchCompute(groupsX, groupsY, 1);
        gpu->gl_MemoryBarrier(SINM__GL_ALL_BARRIER_BITS);
        if (inPlace) {
            // Not glCopyImageSubData, because that does not work with textures that have no mipmaps yet
            gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, target.name);
            sinm__gpu_bind_result(gpu, &result);
            gpu->gl_Uniform1i(0, sinm__gpu_copy);
            gpu->gl_DispatchCompute(groupsX, groupsY, 1);
            gpu->gl_MemoryBarrier(SINM__GL_ALL_BARRIER_BITS);
        }
        ok = sinm__gpu_check(gpu);
    }
    sinm__gpu_end(gpu, &state);
    return ok;
}

SINM_DEF int
sinm_gpu_blend_normal_maps_texture(sinm_gpu *gpu, uint32_t in1, uint32_t in2, uint32_t out)
{
    return sinm__gpu_combine(gpu, in1, in2, out, sinm__gpu_blend, 1.0f, 1.0f);
}

SINM_DEF int
sinm_gpu_composite_texture(sinm_gpu *gpu, uint32_t in1, uint32_t in2, uint32_t out)
{
    return sinm__gpu_combine(gpu, in1, in2, out, sinm__gpu_average, 1.0f, 1.0f);
}

SINM_DEF int
sinm_gpu_normalize_texture(sinm_gpu *gpu, uint32_t texture, float scale, int flipY)
{
    return sinm__gpu_combine(gpu, texture, texture, texture, sinm__gpu_normalize, scale, flipY ? -scale : scale);
}

SINM_DEF const char *
sinm_gpu_error(const sinm_gpu *gpu)
{
    return gpu->error;
}

SINM_DEF void
sinm_gpu_destroy(sinm_gpu *gpu)
{
    if (!gpu) {
        return;
    }
    for (int32_t i = 0; i < sinm__gpu_texture_count; ++i) {
        gpu->gl_DeleteTextures(1, &gpu->textures[i].name);
    }
    gpu->gl_DeleteSamplers(1, &gpu->sampler);
    gpu->gl_DeleteProgram(gpu->convertProgram);
    gpu->gl_DeleteProgram(gpu->blurProgram);
    gpu->gl_DeleteProgram(gpu->normalsProgram);
    gpu->gl_DeleteProgram(gpu->combineProgram);
    SINM_FREE(gpu);
}

SINM_DEF sinm_gpu *
sinm_gpu_create(sinm_gpu_loader loader, const char **error)
{
    static char reason[1024]; // Outlives "gpu", which is freed on failure
    if (error) {
        *error = reason;
    }
    sinm_gpu *gpu = (sinm_gpu *)SINM_MALLOC(sizeof(sinm_gpu));
    if (!gpu) {
        snprintf(reason, sizeof(reason), "Out of memory");
        return NULL;
    }
    memset(gpu, 0, sizeof(*gpu));

    // Check the version first, because some drivers return an address for functions that they do not have.
    // memcpy, because C has no cast from a data pointer to a function pointer.
    void *address = loader("glGetIntegerv");
    int32_t major = 0, minor = 0;
    if (address) {
        memcpy(&gpu->gl_GetIntegerv, &address, sizeof(address));
        gpu->gl_GetIntegerv(SINM__GL_MAJOR_VERSION, &major);
        gpu->gl_GetIntegerv(SINM__GL_MINOR_VERSION, &minor);
    }
    if (major < 4 || (major == 4 && minor < 3)) {
        snprintf(reason, sizeof(reason), "Needs a current OpenGL 4.3 context, and found version %d.%d", (int)major, (int)minor);
        SINM_FREE(gpu);
        return NULL;
    }

    const char *missing = NULL;
#define SINM__GL_LOAD(result, name, parameters)                                                                                            \
    address = loader("gl" #name);                                                                                                          \
    memcpy(&gpu->gl_##name, &address, sizeof(address));                                                                                    \
    missing = address ? missing : "gl" #name;
    SINM__GL_FUNCTIONS(SINM__GL_LOAD)
#undef SINM__GL_LOAD
    if (missing) {
        snprintf(reason, sizeof(reason), "The loader did not find %s", missing);
        SINM_FREE(gpu);
        return NULL;
    }

    sinm__gpu_clear_errors(gpu);
    gpu->gl_GetIntegerv(SINM__GL_MAX_TEXTURE_SIZE, &gpu->maxTextureSize);
    gpu->gl_GenSamplers(1, &gpu->sampler);
    gpu->gl_SamplerParameteri(gpu->sampler, SINM__GL_TEXTURE_MIN_FILTER, SINM__GL_NEAREST);
    gpu->gl_SamplerParameteri(gpu->sampler, SINM__GL_TEXTURE_MAG_FILTER, SINM__GL_NEAREST);
#define SINM__GPU_COMPILE(lines) sinm__gpu_compile(gpu, lines, (int32_t)(sizeof(lines) / sizeof((lines)[0])))
    gpu->convertProgram = SINM__GPU_COMPILE(sinm__convert_shader);
    gpu->blurProgram = gpu->convertProgram ? SINM__GPU_COMPILE(sinm__blur_shader) : 0;
    gpu->normalsProgram = gpu->blurProgram ? SINM__GPU_COMPILE(sinm__normals_shader) : 0;
    gpu->combineProgram = gpu->normalsProgram ? SINM__GPU_COMPILE(sinm__combine_shader) : 0;
#undef SINM__GPU_COMPILE
    if (!gpu->combineProgram || !sinm__gpu_check(gpu)) {
        memcpy(reason, gpu->error, sizeof(reason));
        sinm_gpu_destroy(gpu);
        return NULL;
    }
    if (error) {
        *error = NULL;
    }
    return gpu;
}

#ifdef __cplusplus
}
#endif

#endif // SI_NORMALMAP_GPU_IMPLEMENTATION

/*
Copyright (c) 2026 Jeremy Montgomery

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
