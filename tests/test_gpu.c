// Tests si_normalmap_gpu.h against si_normalmap.h, as C or as C++. Returns 0 if everything passes.
//
//     cl /TC tests\test_gpu.c /link user32.lib gdi32.lib opengl32.lib          (or /TP for C++)
//     cc tests/test_gpu.c -lEGL -lm
//
// Without an OpenGL 4.3 context this only checks that it fails cleanly. Pass "need-gpu" to make that a failure.
// LIBGL_ALWAYS_SOFTWARE=1 runs it without a GPU on Linux with Mesa.
#include <stdio.h>
#include <stdlib.h>

// Counts allocations, and fails the one that "allocsUntilFailure" counts down to.
static int allocsMade = 0;
static int allocsLive = 0;
static int allocsUntilFailure = -1;

static void *
test_malloc(size_t size)
{
    if (allocsUntilFailure >= 0 && allocsUntilFailure-- == 0) return NULL;
    ++allocsMade;
    ++allocsLive;
    return malloc(size);
}

static void
test_free(void *ptr)
{
    if (ptr) --allocsLive;
    free(ptr);
}

#ifdef _WIN32
#include <windows.h> // Before the header, because its macros could get in the way
#endif

// Smaller tasks than normal, to check that splitting the work does not change the result
static int taskSize = 1 << 28;
#define SINM__GPU_TASK_SIZE taskSize

#define SINM_MALLOC(size) test_malloc(size)
#define SINM_FREE(ptr) test_free(ptr)
#define SI_NORMALMAP_GPU_IMPLEMENTATION
#include "../si_normalmap_gpu.h"

// Makes a context without showing a window, and returns 0 if that fails
#ifdef _WIN32
static int
make_context(void)
{
    HWND window = CreateWindowA("STATIC", "test", WS_OVERLAPPEDWINDOW, 0, 0, 16, 16, NULL, NULL, NULL, NULL);
    HDC dc = GetDC(window);
    PIXELFORMATDESCRIPTOR format;
    memset(&format, 0, sizeof(format));
    format.nSize = sizeof(format);
    format.nVersion = 1;
    format.dwFlags = PFD_DRAW_TO_WINDOW | PFD_SUPPORT_OPENGL | PFD_DOUBLEBUFFER;
    format.cColorBits = 32;
    if (!SetPixelFormat(dc, ChoosePixelFormat(dc, &format), &format)) return 0;
    HGLRC context = wglCreateContext(dc);
    return context && wglMakeCurrent(dc, context);
}

static void *
load_gl(const char *name)
{
    void *result = NULL;
    PROC address = wglGetProcAddress(name);
    if (!address) address = (PROC)GetProcAddress(GetModuleHandleA("opengl32.dll"), name);
    memcpy(&result, &address, sizeof(result));
    return result;
}
#else
#include <EGL/egl.h>
#include <EGL/eglext.h>
static int
make_context(void)
{
    EGLDisplay display = eglGetPlatformDisplay(EGL_PLATFORM_SURFACELESS_MESA, EGL_DEFAULT_DISPLAY, NULL);
    if (!eglInitialize(display, NULL, NULL)) return 0;
    eglBindAPI(EGL_OPENGL_API);
    static const EGLint attributes[] = {EGL_CONTEXT_MAJOR_VERSION, 4, EGL_CONTEXT_MINOR_VERSION, 3, EGL_NONE};
    EGLContext context = eglCreateContext(display, EGL_NO_CONFIG_KHR, EGL_NO_CONTEXT, attributes);
    return context && eglMakeCurrent(display, EGL_NO_SURFACE, EGL_NO_SURFACE, context);
}

static void *
load_gl(const char *name)
{
    void *result = NULL;
    __eglMustCastToProperFunctionPointerType address = eglGetProcAddress(name);
    memcpy(&result, &address, sizeof(result));
    return result;
}
#endif

static int failures = 0;
static sinm_gpu *gpu;

static void
expect(int ok, const char *what)
{
    if (!ok) {
        ++failures;
        printf("  FAIL %s: %s\n", what, gpu ? sinm_gpu_error(gpu) : "");
    }
}

static uint32_t randomState = 1;

static float
random_float(float lo, float hi)
{
    randomState = randomState * 1664525u + 1013904223u;
    return lo + (hi - lo) * (float)(randomState >> 8) / 16777216.0f;
}

static int32_t
random_int(int32_t lo, int32_t hi)
{
    return lo + (int32_t)(random_float(0.0f, 0.99999f) * (float)(hi - lo + 1));
}

static void *
new_pixels(int32_t w, int32_t h, size_t bytesPerPixel)
{
    void *p = calloc((size_t)w * h, bytesPerPixel);
    if (!p) exit(2);
    return p;
}

static uint32_t *
make_noise(int32_t w, int32_t h)
{
    uint32_t *p = (uint32_t *)new_pixels(w, h, 4);
    for (size_t i = 0; i < (size_t)w * h; ++i) {
        p[i] = (uint32_t)random_int(0, 0xFFFF) << 16 | (uint32_t)random_int(0, 0xFFFF);
    }
    return p;
}

// Noise, spikes, smooth hills, steps or flat
static float *
make_heights(int32_t w, int32_t h, int32_t kind)
{
    float *p = (float *)new_pixels(w, h, 4);
    for (int32_t y = 0; y < h; ++y) {
        for (int32_t x = 0; x < w; ++x) {
            float v = 0.5f;
            if (kind == 0) v = random_float(0.0f, 1.0f);
            if (kind == 1) v = random_float(0.0f, 1.0f) > 0.97f ? 1.0f : 0.0f;
            if (kind == 2) v = 0.5f + 0.5f * sinf((float)x * 0.1f) * cosf((float)y * 0.13f);
            if (kind == 3) v = (float)((x / 7 + y / 5) % 4) / 3.0f;
            p[(size_t)y * w + x] = v;
        }
    }
    return p;
}

// The largest differences found so far
static int32_t worst = 0;
static float worstFloat = 0.0f;

static int
same_colors(const uint32_t *a, const uint32_t *b, size_t count)
{
    int32_t largest = 0;
    for (size_t i = 0; i < count; ++i) {
        for (int32_t shift = 0; shift < 32; shift += 8) {
            int32_t d = abs((int32_t)((a[i] >> shift) & 0xFFu) - (int32_t)((b[i] >> shift) & 0xFFu));
            largest = sinm__max(largest, d);
        }
    }
    worst = sinm__max(worst, largest);
    return largest <= 1;
}

static int
same_floats(const float *a, const float *b, size_t count, float limit)
{
    float largest = 0.0f;
    for (size_t i = 0; i < count; ++i) {
        float d = fabsf(a[i] - b[i]);
        largest = d <= largest ? largest : d; // Keeps NaN
    }
    if (limit <= 1e-4f) worstFloat = sinm__max(worstFloat, largest);
    return largest <= limit;
}

static void
compare(const char *what, const float *heights, int32_t w, int32_t h, const sinm_options *options)
{
    size_t count = (size_t)w * h;
    uint32_t *a = (uint32_t *)new_pixels(w, h, 4);
    uint32_t *b = (uint32_t *)new_pixels(w, h, 4);
    float *c = (float *)new_pixels(w, h, 12);
    float *d = (float *)new_pixels(w, h, 12);
    expect(sinm_normal_map_from_heights_buffer(heights, a, w, h, options) &&
               sinm_gpu_normal_map_from_heights_buffer(gpu, heights, b, w, h, options) && same_colors(a, b, count),
           what);
    expect(sinm_normal_map_from_heights_float_buffer(heights, c, w, h, options) &&
               sinm_gpu_normal_map_from_heights_float_buffer(gpu, heights, d, w, h, options) && same_floats(c, d, count * 3, 1e-4f),
           what);
    free(a);
    free(b);
    free(c);
    free(d);
}

static void
check_options(void)
{
    static const float blurs[] = {0.0f, 1.0f, 3.0f, 17.5f, 500.0f};
    char name[64];
    for (int32_t i = 0; i < 4 * sinm_kernel_count * 5 * 5; ++i) {
        sinm_options o = sinm_default_options();
        int32_t kind = i / (4 * sinm_kernel_count) % 5;
        o.edge = i & 1 ? sinm_edge_wrap : sinm_edge_clamp;
        o.flipY = i & 2;
        o.kernel = (sinm_kernel_type)(i / 4 % sinm_kernel_count);
        o.blurRadius = blurs[i / (4 * sinm_kernel_count * 5)];
        o.scale = 2.0f;
        float *heights = make_heights(203, 150, kind);
        snprintf(name, sizeof(name), "edge %d, flipY %d, kernel %d, blur %g, heights %d", (int)o.edge, o.flipY, (int)o.kernel, o.blurRadius, (int)kind);
        compare(name, heights, 203, 150, &o);
        free(heights);
    }
    static const float scales[] = {0.0f, 0.01f, -1.0f, 1.0f, 50.0f};
    float *heights = make_heights(203, 150, 0);
    for (int32_t i = 0; i < 5; ++i) {
        sinm_options o = sinm_default_options();
        o.scale = scales[i];
        compare("scale", heights, 203, 150, &o);
    }
    compare("default options", heights, 203, 150, NULL);
    free(heights);
}

static void
check_random(void)
{
    for (int32_t i = 0; i < 1000; ++i) {
        int32_t w = random_int(1, i % 7 ? 90 : 4);
        int32_t h = random_int(1, i % 11 ? 90 : 4);
        float *heights = make_heights(w, h, i % 5);
        sinm_options o = sinm_default_options();
        o.scale = random_float(-5.0f, i % 13 ? 16.0f : 50.0f);
        o.blurRadius = random_int(0, 1) ? 0.0f : random_float(0.0f, 60.0f);
        o.edge = random_int(0, 1) ? sinm_edge_wrap : sinm_edge_clamp;
        o.kernel = (sinm_kernel_type)random_int(0, sinm_kernel_count - 1);
        o.flipY = random_int(0, 1);
        taskSize = random_int(0, 1) ? 1 << 28 : random_int(1, 20000);
        char name[64];
        snprintf(name, sizeof(name), "random map %d, %dx%d", (int)i, (int)w, (int)h);
        compare(name, heights, w, h, &o);
        free(heights);
    }
    taskSize = 1 << 28;
}

// A blur that has several parts in each line, and a huge value that must not leave rounding errors in the rest of the image
static void
check_blur(void)
{
    sinm_options o = sinm_default_options();
    float *heights = make_heights(1100, 700, 2);
    for (int32_t i = 0; i < 8; ++i) {
        o.blurRadius = (float)(i * i * i + 1);
        o.edge = i & 1 ? sinm_edge_wrap : sinm_edge_clamp;
        taskSize = i & 2 ? 100000 : 1 << 28;
        compare("large blur", heights, 1100, 700, &o);
    }
    taskSize = 1 << 28;
    free(heights);

    enum { W = 256, H = 64 };
    uint32_t *out = (uint32_t *)new_pixels(W, H, 4);
    heights = (float *)new_pixels(W, H, 4);
    heights[4 * W + 4] = 1e6f;
    o = sinm_default_options();
    o.scale = 4.0f;
    o.blurRadius = 8.0f;
    expect(sinm_gpu_normal_map_from_heights_buffer(gpu, heights, out, W, H, &o), "blur a large value");
    int32_t bad = 0;
    for (int32_t i = 0; i < W * H; ++i) {
        bad += (i % W > 60 || i / W > 40) && out[i] != 0xFFFE7F7Fu;
    }
    expect(bad == 0, "flat area stays flat after a large value");
    free(heights);
    free(out);
}

static void
check_images(void)
{
    int32_t w = 61, h = 47;
    size_t count = (size_t)w * h;
    uint32_t *in = make_noise(w, h);
    sinm_options o = sinm_default_options();
    for (int32_t i = 0; i < sinm_greyscale_count; ++i) {
        o.greyscale = (sinm_greyscale_type)i;
        uint32_t *a = sinm_normal_map(in, w, h, &o);
        uint32_t *b = sinm_gpu_normal_map(gpu, in, w, h, &o);
        expect(a && b && same_colors(a, b, count), "8 bit image");
        float *c = sinm_normal_map_float(in, w, h, &o);
        float *d = sinm_gpu_normal_map_float(gpu, in, w, h, &o);
        expect(c && d && same_floats(c, d, count * 3, 1e-4f), "8 bit image to floats");
        test_free(a);
        test_free(b);
        test_free(c);
        test_free(d);
    }
    uint32_t *expected = sinm_gpu_normal_map(gpu, in, w, h, NULL);
    expect(sinm_gpu_normal_map_buffer(gpu, in, in, w, h, NULL) && expected && !memcmp(expected, in, count * 4), "in place");
    test_free(expected);
    free(in);
}

typedef void(SINM__GL_API *tex_image_2d)(uint32_t, int32_t, int32_t, int32_t, int32_t, int32_t, uint32_t, uint32_t, const void *);

// "pixels" are 8 bit, and can be NULL
static uint32_t
new_texture(int32_t format, int32_t w, int32_t h, const uint32_t *pixels)
{
    tex_image_2d texImage2D;
    void *address = load_gl("glTexImage2D");
    memcpy(&texImage2D, &address, sizeof(address));
    uint32_t texture = 0;
    gpu->gl_GenTextures(1, &texture);
    gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, texture);
    // Keeps the default filter, which needs mipmaps that are not there
    texImage2D(SINM__GL_TEXTURE_2D, 0, format, w, h, 0, SINM__GL_RGBA, SINM__GL_UNSIGNED_INT_8_8_8_8_REV, pixels);
    gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, 0);
    return texture;
}

static void
read_texture(uint32_t texture, uint32_t type, void *out)
{
    gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, texture);
    gpu->gl_GetTexImage(SINM__GL_TEXTURE_2D, 0, SINM__GL_RGBA, type, out);
    gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, 0);
}

static const int32_t formats[] = {SINM__GL_RGBA8, SINM__GL_RGBA16, SINM__GL_RGBA16F, SINM__GL_RGBA32F};
static const float limits[] = {0.6f / 127.0f, 1.1f / 65535.0f, 1.1f / 2048.0f, 1e-5f}; // Half a step of the format, or a little more

// Reads x, y and z from a texture in any of the formats. Alpha has to be 1.
static void
read_normals(uint32_t texture, int32_t format, float *out, size_t count)
{
    float *pixels = (float *)malloc(count * 16);
    if (!pixels) exit(2);
    read_texture(texture, SINM__GL_FLOAT, pixels);
    int32_t bad = 0;
    for (size_t i = 0; i < count; ++i) {
        bad += pixels[i * 4 + 3] != 1.0f;
        for (size_t c = 0; c < 3; ++c) {
            float v = pixels[i * 4 + c];
            if (format == SINM__GL_RGBA8) v = (v * 255.0f - 127.0f) / 127.0f;
            if (format == SINM__GL_RGBA16) v = v * 2.0f - 1.0f;
            out[i * 3 + c] = v;
        }
    }
    expect(bad == 0, "alpha is 1");
    free(pixels);
}

static void
check_textures(void)
{
    int32_t w = 120, h = 77;
    size_t count = (size_t)w * h;
    float *heights = make_heights(w, h, 2);
    uint32_t *in = make_noise(w, h);
    uint32_t *colors = (uint32_t *)new_pixels(w, h, 4);
    uint32_t *expected = (uint32_t *)new_pixels(w, h, 4);
    float *vectors = (float *)new_pixels(w, h, 12);
    float *expectedVectors = (float *)new_pixels(w, h, 12);
    sinm_options o = sinm_default_options();

    for (int32_t f = 0; f < 4; ++f) {
        uint32_t texture = new_texture(formats[f], w, h, NULL);
        expect(sinm_gpu_set_heights(gpu, heights, w, h), "set heights");
        for (int32_t i = 0; i < 4; ++i) {
            o.scale = 1.0f + (float)i;
            o.blurRadius = i == 1 ? 4.0f : 0.0f; // Must not change the heights that are kept
            expect(sinm_gpu_normal_map_texture(gpu, texture, &o), "write to a texture");
            sinm_normal_map_from_heights_float_buffer(heights, expectedVectors, w, h, &o);
            read_normals(texture, formats[f], vectors, count);
            expect(same_floats(vectors, expectedVectors, count * 3, limits[f]), "texture is the same as the CPU version");
            if (f == 0) {
                sinm_normal_map_from_heights_buffer(heights, expected, w, h, &o);
                read_texture(texture, SINM__GL_UNSIGNED_INT_8_8_8_8_REV, colors);
                expect(same_colors(colors, expected, count), "8 bit texture is the same as the CPU version");
            }
        }
        o = sinm_default_options();
        o.greyscale = sinm_greyscale_average;
        expect(sinm_gpu_set_image(gpu, in, w, h, o.greyscale) && sinm_gpu_normal_map_texture(gpu, texture, NULL), "set image");
        sinm_normal_map_float_buffer(in, expectedVectors, w, h, &o);
        read_normals(texture, formats[f], vectors, count);
        expect(same_floats(vectors, expectedVectors, count * 3, limits[f]), "texture from an image");
        gpu->gl_DeleteTextures(1, &texture);
    }

    uint32_t texture = new_texture(SINM__GL_RGBA8, w, h, NULL);
    uint32_t smaller = new_texture(SINM__GL_RGBA8, w - 1, h, NULL);
    uint32_t red = new_texture(SINM__GL_R32F, w, h, NULL);
    uint32_t cube = 0;
    gpu->gl_GenTextures(1, &cube);
    gpu->gl_BindTexture(0x8513, cube); // GL_TEXTURE_CUBE_MAP
    gpu->gl_BindTexture(0x8513, 0);
    expect(!sinm_gpu_normal_map_texture(gpu, smaller, NULL) && strstr(sinm_gpu_error(gpu), "same size"), "wrong size of texture");
    expect(!sinm_gpu_normal_map_texture(gpu, red, NULL) && strstr(sinm_gpu_error(gpu), "format"), "wrong format of texture");
    expect(!sinm_gpu_normal_map_texture(gpu, cube, NULL), "wrong kind of texture");
    expect(!sinm_gpu_normal_map_texture(gpu, 0, NULL), "no texture");
    expect(!sinm_gpu_blend_normal_maps_texture(gpu, texture, smaller, texture) && sinm_gpu_error(gpu)[0], "blend with a wrong size");
    expect(!sinm_gpu_composite_texture(gpu, texture, texture, red), "composite to a wrong format");
    expect(!sinm_gpu_normalize_texture(gpu, 0, 1.0f, 0), "normalize no texture");
    expect(!gpu->gl_GetError(), "no errors left behind");
    expect(sinm_gpu_normal_map_texture(gpu, texture, NULL) && !sinm_gpu_error(gpu)[0], "works again after a failure");
    expect(!sinm_gpu_set_heights(gpu, heights, 0, h) && !sinm_gpu_normal_map_texture(gpu, texture, NULL), "no heights after a failure");
    gpu->gl_DeleteTextures(1, &texture);
    gpu->gl_DeleteTextures(1, &smaller);
    gpu->gl_DeleteTextures(1, &red);
    gpu->gl_DeleteTextures(1, &cube);
    free(heights);
    free(in);
    free(colors);
    free(expected);
    free(vectors);
    free(expectedVectors);
}

// Blend, composite and normalize, first with 8 bit noise and then with real normal maps in every mix of formats
static void
check_combine(void)
{
    int32_t w = 93, h = 70;
    size_t count = (size_t)w * h;
    uint32_t *in1 = make_noise(w, h);
    uint32_t *in2 = make_noise(w, h);
    uint32_t *colors = (uint32_t *)new_pixels(w, h, 4);
    uint32_t *expected = (uint32_t *)new_pixels(w, h, 4);
    in1[0] = 0xFF7F7F7Fu; // A vector with no length
    in1[1] = 0xFFFFFFFFu;

    for (int32_t i = 0; i < 4; ++i) {
        // The result goes to another texture, over the first input, over the second one, or both inputs are the same
        uint32_t a = new_texture(SINM__GL_RGBA8, w, h, in1);
        uint32_t b = i == 3 ? a : new_texture(SINM__GL_RGBA8, w, h, in2);
        uint32_t out = i == 1 ? a : i == 2 ? b : new_texture(SINM__GL_RGBA8, w, h, NULL);
        sinm_blend_normal_maps_buffer(in1, i == 3 ? in1 : in2, expected, w, h);
        expect(sinm_gpu_blend_normal_maps_texture(gpu, a, b, out), "blend");
        read_texture(out, SINM__GL_UNSIGNED_INT_8_8_8_8_REV, colors);
        expect(same_colors(colors, expected, count), "blend is the same as the CPU version");
        gpu->gl_DeleteTextures(1, &a);
        gpu->gl_DeleteTextures(1, &b);
        gpu->gl_DeleteTextures(1, &out);
    }

    uint32_t a = new_texture(SINM__GL_RGBA8, w, h, in1);
    uint32_t b = new_texture(SINM__GL_RGBA8, w, h, in2);
    uint32_t out = new_texture(SINM__GL_RGBA8, w, h, NULL);
    sinm_composite_buffer(in1, in2, expected, w, h);
    expect(sinm_gpu_composite_texture(gpu, a, b, out), "composite");
    read_texture(out, SINM__GL_UNSIGNED_INT_8_8_8_8_REV, colors);
    expect(!memcmp(colors, expected, count * 4), "composite is exactly the same as the CPU version");
    for (int32_t i = 0; i < 4; ++i) {
        float scale = i < 2 ? 2.5f : i == 2 ? 0.0f : -1.0f;
        memcpy(expected, in1, count * 4);
        sinm_normalize(expected, w, h, scale, i & 1);
        uint32_t texture = new_texture(SINM__GL_RGBA8, w, h, in1);
        expect(sinm_gpu_normalize_texture(gpu, texture, scale, i & 1), "normalize");
        read_texture(texture, SINM__GL_UNSIGNED_INT_8_8_8_8_REV, colors);
        expect(same_colors(colors, expected, count), "normalize is the same as the CPU version");
        gpu->gl_DeleteTextures(1, &texture);
    }
    gpu->gl_DeleteTextures(1, &a);
    gpu->gl_DeleteTextures(1, &b);
    gpu->gl_DeleteTextures(1, &out);

    // Blending two maps has to be the same as the normal map of both heights added together
    float *heights1 = make_heights(w, h, 2);
    float *heights2 = make_heights(w, h, 0);
    float *sum = (float *)new_pixels(w, h, 4);
    float *vectors = (float *)new_pixels(w, h, 12);
    float *expectedVectors = (float *)new_pixels(w, h, 12);
    for (size_t i = 0; i < count; ++i) {
        heights2[i] *= 0.2f;
        sum[i] = heights1[i] + heights2[i];
    }
    sinm_normal_map_from_heights_float_buffer(sum, expectedVectors, w, h, NULL);
    for (int32_t f = 0; f < 64; ++f) {
        int32_t f1 = f % 4, f2 = f / 4 % 4, f3 = f / 16;
        a = new_texture(formats[f1], w, h, NULL);
        b = new_texture(formats[f2], w, h, NULL);
        out = new_texture(formats[f3], w, h, NULL);
        expect(sinm_gpu_set_heights(gpu, heights1, w, h) && sinm_gpu_normal_map_texture(gpu, a, NULL) &&
                   sinm_gpu_set_heights(gpu, heights2, w, h) && sinm_gpu_normal_map_texture(gpu, b, NULL) &&
                   sinm_gpu_blend_normal_maps_texture(gpu, a, b, out),
               "blend two formats");
        read_normals(out, formats[f3], vectors, count);
        float limit = (limits[f1] + limits[f2]) * 4.0f + limits[f3];
        expect(same_floats(vectors, expectedVectors, count * 3, limit), "blend of two formats is right");
        if (f1 == f2 && f2 == f3) {
            // Scaling the slopes by 2 is the same as a normal map with a scale of 2
            sinm_options o = sinm_default_options();
            float *scaled = (float *)new_pixels(w, h, 12);
            o.scale = 2.0f;
            o.flipY = 1;
            sinm_normal_map_from_heights_float_buffer(heights1, scaled, w, h, &o);
            expect(sinm_gpu_normalize_texture(gpu, a, 2.0f, 1), "normalize another format");
            read_normals(a, formats[f1], vectors, count);
            expect(same_floats(vectors, scaled, count * 3, limits[f1] * 4.0f), "normalize another format is right");
            free(scaled);
        }
        gpu->gl_DeleteTextures(1, &a);
        gpu->gl_DeleteTextures(1, &b);
        gpu->gl_DeleteTextures(1, &out);
    }
    free(in1);
    free(in2);
    free(colors);
    free(expected);
    free(heights1);
    free(heights2);
    free(sum);
    free(vectors);
    free(expectedVectors);
}

// Sets everything that the header touches to something unusual, and expects to find it again
static void
check_state(void)
{
    typedef void(SINM__GL_API * gen_buffers)(int32_t, uint32_t *);
    gen_buffers genBuffers;
    void *address = load_gl("glGenBuffers");
    memcpy(&genBuffers, &address, sizeof(address));

    int32_t w = 40, h = 30;
    float *heights = make_heights(w, h, 0);
    uint32_t *expected = (uint32_t *)new_pixels(w, h, 4);
    uint32_t *result = (uint32_t *)new_pixels(w, h, 4);
    expect(sinm_gpu_normal_map_from_heights_buffer(gpu, heights, expected, w, h, NULL), "normal map before the state changes");
    uint32_t mine[2], samplers[2], buffers[2];
    mine[0] = new_texture(SINM__GL_RGBA8, 8, 8, NULL);
    mine[1] = new_texture(SINM__GL_RGBA8, 8, 8, NULL);
    gpu->gl_GenSamplers(2, samplers);
    genBuffers(2, buffers);
    static const char *const lines[] = {"#version 430 core\nlayout(local_size_x = 1) in;\nvoid main() {}\n"};
    uint32_t program = sinm__gpu_compile(gpu, lines, 1);

    gpu->gl_UseProgram(program);
    for (uint32_t i = 0; i < 2; ++i) {
        gpu->gl_ActiveTexture(SINM__GL_TEXTURE0 + i);
        gpu->gl_BindTexture(SINM__GL_TEXTURE_2D, mine[i]);
        gpu->gl_BindSampler(i, samplers[i]); // The default sampler would break the reads
    }
    gpu->gl_ActiveTexture(SINM__GL_TEXTURE0 + 5);
    gpu->gl_BindImageTexture(0, mine[1], 0, 1, 0, 0x88BA, SINM__GL_R32UI); // GL_READ_WRITE
    gpu->gl_BindBuffer(SINM__GL_PIXEL_PACK_BUFFER, buffers[0]);
    gpu->gl_BindBuffer(SINM__GL_PIXEL_UNPACK_BUFFER, buffers[1]);
    for (uint32_t i = 0; i < 6; ++i) {
        int32_t value = i < 2 ? 1 : i == 5 ? 8 : 3;
        gpu->gl_PixelStorei(SINM__GL_PACK_SWAP_BYTES + i, value);
        gpu->gl_PixelStorei(SINM__GL_UNPACK_SWAP_BYTES + i, value);
    }
    expect(!gpu->gl_GetError(), "set up the state");

    // The query functions of the header itself read the state before and after
    sinm__gpu_state before, after;
    sinm__gpu_begin(gpu, &before);
    sinm__gpu_end(gpu, &before);
    sinm_options o = sinm_default_options();
    o.blurRadius = 2.0f;
    expect(sinm_gpu_normal_map_buffer(gpu, (const uint32_t *)(const void *)heights, result, w, h, &o), "normal map of an image");
    expect(sinm_gpu_normal_map_from_heights_buffer(gpu, heights, result, w, h, NULL), "normal map of heights");
    expect(sinm_gpu_blend_normal_maps_texture(gpu, mine[0], mine[1], mine[0]), "blend textures that are bound");
    expect(!gpu->gl_GetError(), "no errors while it puts the state back");
    sinm__gpu_begin(gpu, &after);
    sinm__gpu_end(gpu, &after);
    expect(!memcmp(&before, &after, sizeof(before)), "puts the state back");
    expect(before.program == (int32_t)program && before.activeTexture == SINM__GL_TEXTURE0 + 5 &&
               before.textures[0] == (int32_t)mine[0] && before.textures[1] == (int32_t)mine[1] &&
               before.samplers[0] == (int32_t)samplers[0] && before.samplers[1] == (int32_t)samplers[1] &&
               before.image[0] == (int32_t)mine[1] && before.image[4] == 0x88BA && before.unpack[2] == 3 && before.pack[5] == 8 &&
               before.packBuffer == (int32_t)buffers[0] && before.unpackBuffer == (int32_t)buffers[1],
           "reads the state");
    expect(!memcmp(expected, result, (size_t)w * h * 4), "the state does not change the result");

    gpu->gl_UseProgram(0);
    gpu->gl_DeleteProgram(program);
    gpu->gl_BindBuffer(SINM__GL_PIXEL_PACK_BUFFER, 0);
    gpu->gl_BindBuffer(SINM__GL_PIXEL_UNPACK_BUFFER, 0);
    for (uint32_t i = 0; i < 2; ++i) {
        gpu->gl_BindSampler(i, 0);
    }
    gpu->gl_DeleteSamplers(2, samplers);
    gpu->gl_DeleteTextures(2, mine);
    for (uint32_t i = 0; i < 6; ++i) {
        gpu->gl_PixelStorei(SINM__GL_PACK_SWAP_BYTES + i, i == 5 ? 4 : 0);
        gpu->gl_PixelStorei(SINM__GL_UNPACK_SWAP_BYTES + i, i == 5 ? 4 : 0);
    }
    gpu->gl_ActiveTexture(SINM__GL_TEXTURE0);
    free(expected);
    free(result);
    free(heights);
}

static void
check_failures(void)
{
    uint32_t in[4] = {0, 0xFFu, 0xFFFFu, 0xFFFFFFu};
    uint32_t out[4];
    float vectors[12];
    float heights[4] = {0.0f, 1.0f, 0.5f, 0.0f};
    sinm_options o = sinm_default_options();

    expect(!sinm_gpu_normal_map(gpu, in, 0, 2, NULL) && !sinm_gpu_normal_map_buffer(gpu, in, out, 2, -1, NULL), "bad size");
    expect(!sinm_gpu_normal_map_float(gpu, in, 2, 0, NULL), "bad size of a float map");
    expect(!sinm_gpu_normal_map(gpu, in, gpu->maxTextureSize + 1, 1, NULL) && strstr(sinm_gpu_error(gpu), "largest"), "too large");
    o.kernel = sinm_kernel_count;
    expect(!sinm_gpu_normal_map(gpu, in, 2, 2, &o) && strstr(sinm_gpu_error(gpu), "kernel"), "bad kernel");
    expect(!sinm_gpu_normal_map_from_heights_buffer(gpu, heights, out, 2, 2, &o), "bad kernel with float heights");
    o = sinm_default_options();
    o.greyscale = sinm_greyscale_count;
    expect(!sinm_gpu_normal_map(gpu, in, 2, 2, &o) && strstr(sinm_gpu_error(gpu), "greyscale"), "bad greyscale type");
    expect(!sinm_gpu_set_image(gpu, in, 2, 2, (sinm_greyscale_type)-1), "bad greyscale type for a texture");
    expect(sinm_gpu_normal_map_from_heights_buffer(gpu, heights, out, 2, 2, &o), "float heights ignore the greyscale type");
    expect(sinm_gpu_normal_map_from_heights_float_buffer(gpu, heights, vectors, 2, 2, &o), "the same with floats");

    // Fail each allocation in turn
    int live = allocsLive;
    for (int32_t i = 0; i < 2; ++i) {
        allocsMade = 0;
        void *result = i ? (void *)sinm_gpu_normal_map_float(gpu, in, 2, 2, NULL) : (void *)sinm_gpu_normal_map(gpu, in, 2, 2, NULL);
        expect(result && allocsMade == 1, "one allocation");
        test_free(result);
        allocsUntilFailure = 0;
        result = i ? (void *)sinm_gpu_normal_map_float(gpu, in, 2, 2, NULL) : (void *)sinm_gpu_normal_map(gpu, in, 2, 2, NULL);
        expect(!result && strstr(sinm_gpu_error(gpu), "memory"), "failed allocation returns NULL");
        allocsUntilFailure = -1;
    }
    expect(allocsLive == live, "no leaks");
}

static const char *missingName;

static void *
load_with_gap(const char *name)
{
    return missingName && !strcmp(name, missingName) ? NULL : load_gl(name);
}

static void *
load_nothing(const char *name)
{
    (void)name;
    return NULL;
}

int
main(int argc, char **argv)
{
    const char *error = NULL;
    expect(!sinm_gpu_create(load_nothing, &error) && error && strstr(error, "4.3"), "no OpenGL");
    expect(!sinm_gpu_create(load_nothing, NULL), "no OpenGL, without asking why");
    sinm_gpu_destroy(NULL);

    int hasContext = make_context();
    gpu = hasContext ? sinm_gpu_create(load_gl, &error) : NULL;
    if (!gpu) {
        int needGpu = argc > 1 && !strcmp(argv[1], "need-gpu");
        printf("%s, nothing to test with: %s\n", failures || needGpu ? "FAILED" : "skipped", hasContext ? error : "no context");
        return failures || needGpu;
    }
    expect(!error, "no error on success");
    missingName = "glDispatchCompute";
    expect(!sinm_gpu_create(load_with_gap, &error) && strstr(error, missingName), "missing function");

    check_options();
    check_random();
    check_blur();
    check_images();
    check_textures();
    check_combine();
    check_state();
    check_failures();
    sinm_gpu_destroy(gpu);
    gpu = NULL;
    expect(allocsLive == 0, "everything is freed");

    const char *(SINM__GL_API * getString)(uint32_t);
    void *address = load_gl("glGetString");
    memcpy(&getString, &address, sizeof(address));
    printf("%s, largest difference %d out of 255, %.7f for floats, %d bit, %s\n",
           failures ? "FAILED" : "passed",
           (int)worst,
           worstFloat,
           (int)sizeof(void *) * 8,
           getString(0x1F01)); // GL_RENDERER
    return failures > 0;
}
