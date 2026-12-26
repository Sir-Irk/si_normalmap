# Which work changes when the user adjusts strength?

Andreas Fredriksson's [Context is Everything](https://vimeo.com/644068002)
shows how a JSON reader changed once the author traced the lifetime of
each node and found that the caller needed only a histogram. First he
[shared storage](https://vimeo.com/644068002#t=15m00s), then he
[removed the tree](https://vimeo.com/644068002#t=18m34s). Here the
same question can lead us to *keep* an intermediate result.

## One image, four scales

For one packed map, start with `sinm_normal_map_buffer`. For repeated
adjustments, compare four calls with this alternative.

1. Run `sinm_height_map_buffer` once into a caller-owned float plane.
   If blur is enabled, use `sinm_blur_height_map` once with matching
   edge mode and separate scratch. It modifies the plane in place.
2. In a local options copy, set `blurRadius` to zero after preblurring.
   Keep the edge mode for gradient sampling. Vary only `scale` and use
   `sinm_normal_map_from_heights_buffer` for each result.
3. Change one source pixel without changing its address. A cache keyed
   by pointer will now serve stale heights. Rebuild for source content,
   dimensions or greyscale changes. Recompute a blurred plane from clean
   heights when blur radius or its edge mode changes. Check for failure
   before making a new plane visible.

Try 203 × 150 pixels, wrap, default luminance and Sobel, with scales
0.5, 1, 1.5 and 2. Set packed pixel `i` to `(i * 2654435761u) | 0xff000000u`
using a zero-based 32-bit unsigned index. With header `e9420b5`, four
image calls made four library allocations at radius 0 and eight at radius
2. Preparing once with caller scratch made zero in both cases. All four
packed outputs matched exactly within each tested GCC build. Count via
`SINM_MALLOC` and `SINM_FREE`. Each caller plane still costs 121,800 bytes
with four-byte floats. Time both one result and the full sequence,
including preparation and disposal, before recommending reuse.

## What could go wrong?

- Test a flat field and a ramp with both Y orientations. Check every
  kernel, clamp and wrap, narrow images, partial vectors and in-place
  packed image output. Exercise invalid kernels and allocation failures.
- For float output, compare the three components before rounding. Use
  `sinm_normal_map_from_heights_float_buffer` with non-overlapping storage.
  A packed comparison can hide errors. Keep the independent calculations
  in [tests/test.c](tests/test.c) alongside comparisons of public calls.

## How to check a change

Run from the repository root on Linux. The [CI matrix](.github/workflows/test.yml)
covers additional compilers, targets and sanitizers.

```sh
out=$(mktemp -d)
gcc -std=c99 -O2 -Wall -Wextra -DSINM_USE_SIMD=0 tests/test.c -o "$out/scalar" -lm && "$out/scalar"
g++ -std=c++11 -x c++ -O2 -Wall -Wextra tests/test.c -o "$out/default" -lm && "$out/default"
```

For SIMD changes, test both languages across supported builds. On x86-64
use `-march=x86-64` for SSE2 and `-mavx2` on capable machines, each in
place of the scalar define. Confirm the path printed by each test.

For timings, fix compiler, flags, hardware, inputs, output and quality.
Repeat in alternating order. Report median milliseconds, spread, memory
and parity. If testing a GPU path, verify the device and separate a
resident texture from a CPU result. Include setup, transfers, waits and
any required readback. Re-profile after each change. Prefer the simpler
path when the budget is met or the difference is within run-to-run noise.
