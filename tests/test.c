// Tests si_normalmap.h through its public functions, as C or as C++. Returns 0 if everything passes.
//
//     cl /TC tests\test.c          (or /TP for C++)
//     cc tests/test.c -lm
//
// Results are compared with simple versions written here, so the SIMD and the scalar code are both held to the same answer.
#include <stdio.h>
#include <stdlib.h>

// Counts live allocations, and fails the one that "allocsUntilFailure" counts down to.
static int allocsLive = 0;
static int allocsUntilFailure = -1;

static void *
test_malloc(size_t size)
{
    if (allocsUntilFailure >= 0 && allocsUntilFailure-- == 0) return NULL;
    ++allocsLive;
    return malloc(size);
}

static void
test_free(void *ptr)
{
    if (ptr) --allocsLive;
    free(ptr);
}

#define SINM_MALLOC(size) test_malloc(size)
#define SINM_FREE(ptr) test_free(ptr)
#define SI_NORMALMAP_IMPLEMENTATION
#include "../si_normalmap.h"

#define FLAT (127u | 127u << 8 | 254u << 16 | 255u << 24)

static int failures = 0;

static void
expect(int ok, const char *what)
{
    if (!ok) {
        ++failures;
        printf("  FAIL %s\n", what);
    }
}

static uint32_t *
make_noise(int32_t w, int32_t h, uint32_t seed)
{
    uint32_t *p = (uint32_t *)malloc((size_t)w * h * sizeof(uint32_t));
    for (int32_t i = 0; i < w * h; ++i) {
        seed = seed * 1664525u + 1013904223u;
        p[i] = (seed >> 8) | 255u << 24;
    }
    return p;
}

static int32_t
channel(uint32_t c, int32_t i)
{
    return (int32_t)((c >> (i * 8)) & 0xFFu);
}

// Rounding may go either way when a value lands next to a half, so channels may differ by 1.
static void
compare(const char *name, const uint32_t *result, const uint32_t *expected, int32_t w, int32_t h)
{
    int32_t bad = 0, first = 0;
    for (int32_t i = 0; i < w * h; ++i) {
        int32_t worst = 0;
        for (int32_t c = 0; c < 4; ++c) {
            int32_t d = abs(channel(result[i], c) - channel(expected[i], c));
            if (d > worst) worst = d;
        }
        if (worst > 1 && !bad++) first = i;
    }
    if (bad) {
        ++failures;
        printf("  FAIL %s %dx%d: %d pixels differ, first at x=%d y=%d: 0x%08X instead of 0x%08X\n", name, (int)w, (int)h, (int)bad,
               (int)(first % w), (int)(first / w), (unsigned)result[first], (unsigned)expected[first]);
    }
}

static uint32_t
expected_color(double x, double y, double z)
{
    double len = sqrt(x * x + y * y + z * z);
    double invLen = (len > 1e-4) ? 1.0 / len : 0.0;
    uint32_t r = (uint32_t)((1.0 + x * invLen) * 127.0 + 0.5);
    uint32_t g = (uint32_t)((1.0 + y * invLen) * 127.0 + 0.5);
    uint32_t b = (uint32_t)((1.0 + z * invLen) * 127.0 + 0.5);
    return r | g << 8 | b << 16 | 255u << 24;
}

static double
expected_grey(uint32_t c, sinm_greyscale_type type)
{
    int32_t r = channel(c, 0), g = channel(c, 1), b = channel(c, 2);
    int32_t high = (r > g) ? r : g, low = (r < g) ? r : g;
    if (b > high) high = b;
    if (b < low) low = b;
    switch (type) {
        case sinm_greyscale_lightness: return (high + low) / 2.0;
        case sinm_greyscale_average: return (r + g + b) / 3.0;
        case sinm_greyscale_luminance: return 0.21 * r + 0.72 * g + 0.07 * b;
        default: return r;
    }
}

static double
height_at(const float *heights, int32_t x, int32_t y, int32_t w, int32_t h, sinm_edge_mode edge)
{
    if (edge == sinm_edge_wrap) {
        x = (x + w) % w;
        y = (y + h) % h;
    }
    x = (x < 0) ? 0 : (x >= w) ? w - 1 : x;
    y = (y < 0) ? 0 : (y >= h) ? h - 1 : y;
    return heights[y * w + x];
}

static void
check_images(int32_t w, int32_t h)
{
    // Heap blocks of the exact size, so that a sanitizer catches any access outside of the image
    size_t size = (size_t)w * h * sizeof(uint32_t);
    uint32_t *in = make_noise(w, h, 1);
    uint32_t *in2 = make_noise(w, h, 2);
    uint32_t *out = (uint32_t *)malloc(size);
    uint32_t *expected = (uint32_t *)malloc(size);
    float *heights = (float *)malloc((size_t)w * h * sizeof(float));
    float *vectors = (float *)malloc((size_t)w * h * 3 * sizeof(float));

    for (int32_t t = sinm_greyscale_none; t < sinm_greyscale_count; ++t) {
        sinm_greyscale_type type = (sinm_greyscale_type)t;
        int32_t bad = 0;
        sinm_height_map_buffer(in, heights, w, h, type);
        for (int32_t i = 0; i < w * h; ++i) {
            double grey = expected_grey(in[i], type);
            bad += !(fabs(heights[i] - grey / 255.0) <= 1e-6);
            expected[i] = (uint32_t)(grey + 0.5) * 0x010101u | 255u << 24;
        }
        expect(bad == 0, "height map");
        sinm_greyscale_buffer(in, out, w, h, type);
        compare("greyscale", out, expected, w, h);
        memcpy(out, in, size);
        sinm_greyscale_buffer(out, out, w, h, type);
        compare("greyscale in place", out, expected, w, h);
    }

    // Weights of the middle and the side pixels, which add up to 4 so that every kernel gives the same strength
    const double middleWeights[] = {2.0, 2.5, 4.0};
    const double sideWeights[] = {1.0, 0.75, 0.0};
    for (int32_t i = 0; i < 4 * sinm_kernel_count; ++i) {
        sinm_options options = sinm_default_options();
        options.scale = 0.5f;
        options.flipY = i & 1;
        options.edge = (i & 2) ? sinm_edge_wrap : sinm_edge_clamp;
        options.kernel = (sinm_kernel_type)(i / 4);
        for (int32_t y = 0; y < h; ++y) {
            for (int32_t x = 0; x < w; ++x) {
                double dx = 0.0, dy = 0.0;
                for (int32_t k = -1; k <= 1; ++k) {
                    double weight = (k == 0) ? middleWeights[i / 4] : sideWeights[i / 4];
                    dx += weight * (height_at(heights, x - 1, y + k, w, h, options.edge) - height_at(heights, x + 1, y + k, w, h, options.edge));
                    dy += weight * (height_at(heights, x + k, y - 1, w, h, options.edge) - height_at(heights, x + k, y + 1, w, h, options.edge));
                }
                expected[y * w + x] = expected_color(dx * options.scale, dy * options.scale * (options.flipY ? -1.0 : 1.0), 1.0);
            }
        }
        expect(sinm_normal_map_from_heights_buffer(heights, out, w, h, &options) == 1, "normal map from heights returns 1");
        compare("normal map from heights", out, expected, w, h);

        int32_t bad = 0;
        expect(sinm_normal_map_from_heights_float_buffer(heights, vectors, w, h, &options) == 1, "float normal map returns 1");
        for (int32_t k = 0; k < w * h; ++k) {
            const float *v = &vectors[k * 3];
            bad += !(fabs(sqrt((double)v[0] * v[0] + (double)v[1] * v[1] + (double)v[2] * v[2]) - 1.0) <= 1e-6);
            out[k] = expected_color(v[0], v[1], v[2]);
        }
        expect(bad == 0, "float normals have a length of 1");
        compare("float normal map", out, expected, w, h);

        // The heights are from the last greyscale type, which is luminance and the default
        uint32_t *allocated = sinm_normal_map(in, w, h, &options);
        expect(allocated != NULL, "normal map is not NULL");
        if (allocated) compare("normal map", allocated, expected, w, h);
        SINM_FREE(allocated);
    }

    for (int32_t i = 0; i < w * h; ++i) {
        expected[i] = 255u << 24;
        for (int32_t c = 0; c < 3; ++c) {
            expected[i] |= (uint32_t)((channel(in[i], c) + channel(in2[i], c)) / 2) << (c * 8);
        }
    }
    uint32_t *composite = sinm_composite(in, in2, w, h);
    expect(composite != NULL, "composite is not NULL");
    if (composite) compare("composite", composite, expected, w, h);
    SINM_FREE(composite);

    in[0] = 127u | 127u << 8 | 127u << 16 | 255u << 24; // a vector with no length
    for (int32_t i = 0; i < w * h; ++i) {
        double x = channel(in[i], 0) - 127, y = channel(in[i], 1) - 127, z = channel(in[i], 2) - 127;
        expected[i] = expected_color(x * 2.0, y * -2.0, z);
    }
    sinm_normalize(in, w, h, 2.0f, 1);
    compare("normalize", in, expected, w, h);

    free(in);
    free(in2);
    free(out);
    free(expected);
    free(heights);
    free(vectors);
}

// Blending adds the slopes of two maps. The noise is changed to point away from the surface, like every generated map does.
static void
check_blend(int32_t w, int32_t h)
{
    size_t size = (size_t)w * h * sizeof(uint32_t);
    uint32_t *a = make_noise(w, h, 5);
    uint32_t *b = make_noise(w, h, 6);
    uint32_t *expected = (uint32_t *)malloc(size);
    for (int32_t i = 0; i < w * h; ++i) {
        a[i] |= 192u << 16; // z is at least 65
        b[i] |= 192u << 16;
        double az = channel(a[i], 2) - 127, bz = channel(b[i], 2) - 127;
        double x = (channel(a[i], 0) - 127) / az + (channel(b[i], 0) - 127) / bz;
        double y = (channel(a[i], 1) - 127) / az + (channel(b[i], 1) - 127) / bz;
        expected[i] = expected_color(x, y, 1.0);
    }
    uint32_t *blended = sinm_blend_normal_maps(a, b, w, h);
    expect(blended != NULL, "blend is not NULL");
    if (blended) compare("blend", blended, expected, w, h);
    SINM_FREE(blended);
    sinm_blend_normal_maps_buffer(a, b, a, w, h);
    compare("blend in place", a, expected, w, h);
    free(a);
    free(b);
    free(expected);
}

// A blur must keep the average of a tiling image and leave a flat one alone, with every radius that fits and some that do not.
static void
check_blur(int32_t w, int32_t h)
{
    uint32_t *noise = make_noise(w, h, 3);
    float *heights = (float *)malloc((size_t)w * h * sizeof(float));
    float *temp = (float *)malloc((size_t)w * h * sizeof(float));
    for (int32_t radius = 0; radius <= (w > h ? w : h); ++radius) {
        double before = 0.0, after = 0.0;
        sinm_height_map_buffer(noise, heights, w, h, sinm_greyscale_luminance);
        for (int32_t i = 0; i < w * h; ++i) before += heights[i];
        expect(sinm_blur_height_map(heights, temp, w, h, (float)radius, sinm_edge_wrap) == 1, "blur returns 1");
        for (int32_t i = 0; i < w * h; ++i) after += heights[i];
        expect(fabs(before - after) <= 1e-6 * w * h, "blur keeps the average");

        int32_t bad = 0;
        for (int32_t i = 0; i < w * h; ++i) heights[i] = 0.25f;
        sinm_blur_height_map(heights, NULL, w, h, (float)radius, sinm_edge_clamp);
        for (int32_t i = 0; i < w * h; ++i) bad += !(fabs(heights[i] - 0.25) <= 1e-6);
        expect(bad == 0, "blur leaves a flat image alone");
    }
    free(noise);
    free(heights);
    free(temp);
}

// The blur must keep a gentle slope smooth, and a huge value must not leave rounding errors behind in the rest of the image.
static void
check_blur_precision(void)
{
    enum { W = 256, H = 64 };
    uint32_t *out = (uint32_t *)malloc(W * H * sizeof(uint32_t));
    float *heights = (float *)malloc(W * H * sizeof(float));
    sinm_options options = sinm_default_options();
    options.scale = 4.0f;
    options.blurRadius = 8.0f;

    for (int32_t i = 0; i < W * H; ++i) heights[i] = (float)(i % W * 40 / W) / 255.0f;
    sinm_normal_map_from_heights_buffer(heights, out, W, H, &options);
    int32_t bad = 0;
    for (int32_t x = 40; x < W - 40; ++x) {
        int32_t red = channel(out[H / 2 * W + x], 0);
        bad += red < 124 || red > 125; // 127 - 127 * 8 * 4 * (40 / 256 / 255) is 124.5
    }
    expect(bad == 0, "blurred ramp has one slope");

    for (int32_t i = 0; i < W * H; ++i) heights[i] = 0.0f;
    heights[4 * W + 4] = 1e6f;
    sinm_normal_map_from_heights_buffer(heights, out, W, H, &options);
    bad = 0;
    for (int32_t i = 0; i < W * H; ++i) {
        bad += (i % W > 60 || i / W > 40) && out[i] != FLAT;
    }
    expect(bad == 0, "flat area stays flat after a large value");

    free(out);
    free(heights);
}

// compare() allows a difference of 1, which would hide luminance being cut off instead of rounded.
static void
check_luminance_rounding(void)
{
    uint32_t reds[256], out[256];
    int32_t bad = 0;
    for (uint32_t i = 0; i < 256; ++i) reds[i] = i | 255u << 24;
    // One pixel at a time only uses the scalar code
    for (int32_t i = 0; i < 256; ++i) sinm_greyscale_buffer(&reds[i], &out[i], 1, 1, sinm_greyscale_luminance);
    for (int32_t i = 0; i < 256; ++i) {
        // 0.21 * 50, 150 and 250 land on a half, which may round either way
        if (i % 100 != 50) bad += channel(out[i], 0) != (int32_t)(0.21 * i + 0.5);
    }
    expect(bad == 0, "luminance rounds to nearest");
}

static void
check_failures(void)
{
    enum { W = 19, H = 11 };
    uint32_t *in = make_noise(W, H, 4);
    uint32_t out[W * H];
    sinm_options options = sinm_default_options();

    expect(!sinm_normal_map(in, 0, H, NULL) && !sinm_normal_map(in, W, -1, NULL), "bad size returns NULL");
    options.greyscale = sinm_greyscale_count;
    expect(!sinm_normal_map_buffer(in, out, W, H, &options), "bad greyscale type returns 0");

    options = sinm_default_options();
    options.blurRadius = 2.0f;
    for (int32_t i = 0; i < 3; ++i) {
        allocsUntilFailure = i;
        expect(!sinm_normal_map(in, W, H, &options), "out of memory returns NULL");
    }
    allocsUntilFailure = 0;
    expect(!sinm_composite(in, in, W, H), "out of memory composite returns NULL");
    allocsUntilFailure = -1;
    expect(allocsLive == 0, "everything is freed");
    free(in);
}

int
main(void)
{
    const int32_t sizes[][2] = {{1, 1}, {1, 9}, {3, 3}, {7, 5}, {8, 8}, {9, 4}, {16, 3}, {17, 16}, {31, 2}, {64, 33}, {1100, 9}};
    for (size_t i = 0; i < sizeof(sizes) / sizeof(sizes[0]); ++i) {
        check_images(sizes[i][0], sizes[i][1]);
        check_blend(sizes[i][0], sizes[i][1]);
        if (sizes[i][0] <= 64) check_blur(sizes[i][0], sizes[i][1]);
    }
    check_blur(1100, 3); // wider than the strips of the vertical blur
    check_blur_precision();
    check_luminance_rounding();
    check_failures();

#if SINM_USE_SIMD
    printf("%s, SIMD width %d, %d bit\n", failures ? "FAILED" : "passed", SINM_SIMD_WIDTH, (int)sizeof(void *) * 8);
#else
    printf("%s, scalar, %d bit\n", failures ? "FAILED" : "passed", (int)sizeof(void *) * 8);
#endif
    return failures != 0;
}
