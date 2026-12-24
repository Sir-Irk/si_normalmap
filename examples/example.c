#define SI_NORMALMAP_IMPLEMENTATION
#define SI_NORMALMAP_STATIC
#include "../si_normalmap.h"

// stb_image and stb_image_write not included in this repo
// get them from here https://github.com/nothings/stb
#define STB_IMAGE_IMPLEMENTATION
#include "stb_image.h"

#define STB_IMAGE_WRITE_IMPLEMENTATION
#include "stb_image_write.h"

// #include "benchmark.h"

int
main(void)
{
    int x, y;
    printf("Loading image...\n");
    uint32_t *pixels = (uint32_t *)stbi_load("albedo.png", &x, &y, NULL, 4);
    assert(pixels);

    printf("Generating normal map...\n");
    // Make 2 normal maps at different blur radii and strength and composite them
    // together.
    sinm_options options = sinm_default_options();
    options.edge = sinm_edge_wrap; // The texture tiles
    options.scale = 2.0f;
    options.blurRadius = 1.0f;
    uint32_t *nm0 = sinm_normal_map(pixels, x, y, &options);

    options.scale = 3.0f;
    options.blurRadius = 8.0f;
    uint32_t *nm1 = sinm_normal_map(pixels, x, y, &options);

    uint32_t *composite = sinm_composite(nm0, nm1, x, y);
    sinm_normalize(composite, x, y, 1.0f, 0);

    printf("Writing to file normal.png...\n");
    stbi_write_png("normal.png", x, y, 4, composite, 0);

    free(nm0);
    free(nm1);
    free(composite);
    free(pixels);
}
