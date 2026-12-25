# si_normalmap

A small normal map generator in a single C header. Give it an image or a height map and it gives you back a normal map.

![The same woven texture on two smooth rings, without and with the normal map](examples/weave_lighting.jpg)

*The same smooth ring twice: color only on the left, with a generated normal map on the right.*

- Runs on the CPU and only needs the C standard library
- Works from color images, or from float heights for 16 bit and generated height maps
- Writes 8 bit colors, or floats for 16 bit and float textures
- Gaussian blur to smooth out noise or bring out larger shapes
- Wrapping edges for textures that tile
- Layers fine and broad detail by blending normal maps
- Uses SSE2 or AVX2 on x86, with a scalar fallback everywhere else

## Basic use

Copy `si_normalmap.h` into your project and define `SI_NORMALMAP_IMPLEMENTATION` in one file before including it. These examples load and save images with the [stb libraries](https://github.com/nothings/stb) and leave out error checking.

```C
#define SI_NORMALMAP_IMPLEMENTATION
#include "si_normalmap.h"

#define STB_IMAGE_IMPLEMENTATION
#include "stb_image.h"
#define STB_IMAGE_WRITE_IMPLEMENTATION
#include "stb_image_write.h"

int main(void)
{
    int w, h;
    uint32_t *pixels = (uint32_t *)stbi_load("albedo.png", &w, &h, NULL, 4);

    sinm_options options = sinm_default_options();
    options.scale = 2.0f;
    options.blurRadius = 1.0f;
    uint32_t *normals = sinm_normal_map(pixels, w, h, &options);

    stbi_write_png("normal.png", w, h, 4, normals, 0);

    free(normals);
    free(pixels);
    return 0;
}
```

Build it as C99 or C++11 or later. With GCC or Clang:

```
clang -O3 -march=native example.c -o example -lm
```

`-march=native` turns on AVX2 if your CPU has it. Leave it out if the program has to run on older machines.

## Options

Start from `sinm_default_options()` and change what you need, or pass `NULL` to use the defaults.

| Option | Default | What it does |
| --- | --- | --- |
| `scale` | `1` | Strength. Positive raises bright areas, negative sinks them |
| `blurRadius` | `0` | Blur before generating normals. Below 1 is off |
| `greyscale` | `sinm_greyscale_luminance` | How color becomes height: `luminance`, `average`, `lightness`, or `none` if the image is already grey |
| `edge` | `sinm_edge_clamp` | Sets the texture wrapping mode. Use `sinm_edge_wrap` for textures that tile |
| `kernel` | `sinm_kernel_sobel` | How slopes are measured. `sinm_kernel_scharr` follows diagonals and curves more evenly. `sinm_kernel_central` is the sharpest, but shows noise, so it suits clean height maps |
| `flipY` | `0` | Green points down the image by default (DirectX style). Set to 1 for up (OpenGL style) |

## Layering detail

A small blur keeps fine detail and a large one picks up the overall shape. Make one of each and blend them:

```C
sinm_options options = sinm_default_options();
options.edge = sinm_edge_wrap;

options.scale = 1.0f;
options.blurRadius = 1.0f;
uint32_t *fine = sinm_normal_map(pixels, w, h, &options);

options.scale = 1.5f;
options.blurRadius = 8.0f;
uint32_t *broad = sinm_normal_map(pixels, w, h, &options);

uint32_t *normals = sinm_blend_normal_maps(fine, broad, w, h);
```

The blend keeps the full strength of both maps. `sinm_composite` averages them instead, which flattens the result.

The full program is in [examples/example.c](examples/example.c). It turns this brick texture (from opengameart.org) into this normal map:

| Input | Normal map |
| --- | --- |
| ![Brick texture](examples/albedo.png) | ![Brick normal map](examples/bricks_normal.png) |

![Brick wall without and with normal maps](examples/bricks_lighting.jpg)

*Left: without a normal map. Right: with the normal map above, plus a fine tiling detail map added in the renderer.*

## Height maps

8 bit heights can leave visible steps on smooth slopes. If you have 16 bit or generated heights, pass them as floats:

```C
uint16_t *pixels = stbi_load_16("height.png", &w, &h, NULL, 1);
float *heights = (float *)malloc(sizeof(float) * w * h);
for (int i = 0; i < w * h; ++i) {
    heights[i] = pixels[i] / 65535.0f;
}

uint32_t *normals = (uint32_t *)malloc(sizeof(uint32_t) * w * h);
sinm_normal_map_from_heights_buffer(heights, normals, w, h, &options);
```

The rings at the top were made this way, from a generated weave:

| Heights | Normal map |
| --- | --- |
| ![Weave height map](examples/weave_height.png) | ![Weave normal map](examples/weave_normal.png) |

## Float output

8 bit normal maps can also leave steps, which show up in reflections on smooth, shiny surfaces. `sinm_normal_map_float` skips the rounding and returns three floats per pixel: x, y and z from -1 to 1. To store them as 16 bit:

```C
float *normals = sinm_normal_map_float(pixels, w, h, &options);
uint16_t *rgb = (uint16_t *)malloc(sizeof(uint16_t) * 3 * w * h);
for (int i = 0; i < w * h * 3; ++i) {
    rgb[i] = (uint16_t)((normals[i] + 1.0f) * 32767.5f + 0.5f);
}
```

Use `sinm_normal_map_from_heights_float_buffer` if you start from float heights. `stb_image_write` can't save 16 bit PNGs, so you need another library for that.

Every function is documented at the top of [si_normalmap.h](si_normalmap.h), including versions that write to your own buffer and how to replace `malloc`.

## Upgrading from 1.x

Version 2.0 changes the API, so old calls won't build until you update them. The changelog at the top of the header shows each old call next to its replacement. A positive `scale` now raises bright areas instead of sinking them, so negate it to keep the old look.

## Why no GPU version?

I don't want the library tied to a specific graphics API, or bloated by supporting several of them, so this header stays CPU only.

## License

[MIT](LICENSE)
