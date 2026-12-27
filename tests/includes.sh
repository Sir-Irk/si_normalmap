#!/bin/sh
# Checks how the two headers can be included, and that si_normalmap.h has nothing to do with OpenGL.
#     CC="gcc -std=c99" sh tests/includes.sh
CC=${CC:-cc}
root=$(cd "$(dirname "$0")/.." && pwd)
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
cd "$dir" || exit 1
failures=0

fail() {
    echo "  FAIL $1"
    failures=$((failures + 1))
}

cpu='#include "si_normalmap.h"'
gpu='#include "si_normalmap_gpu.h"'
cpuOn='#define SI_NORMALMAP_IMPLEMENTATION'
gpuOn='#define SI_NORMALMAP_GPU_IMPLEMENTATION'
useCpu='int main(void) { sinm_options o = sinm_default_options(); return o.scale != 1.0f; }'
useGpu='static void *none(const char *n) { (void)n; return NULL; }
int main(void) { sinm_options o = sinm_default_options(); return o.scale != 1.0f || sinm_gpu_create(none, NULL) != NULL; }'

# Builds a file from the given lines with only the math library, and runs it
works() {
    name=$1
    shift
    printf '%s\n' "$@" > main.c
    $CC -Wall -Wextra -Werror -I "$root" main.c -o main -lm > log 2>&1 && ./main || { fail "$name"; cat log; }
}

# The compiler has to stop with a message that contains the text
stops() {
    name=$1
    text=$2
    folder=$3
    printf '%s\n%s\n%s\n' "$gpuOn" "$gpu" "$useGpu" > main.c
    if $CC -I "$folder" main.c -o main -lm > log 2>&1; then
        fail "$name"
    elif ! grep -q "$text" log; then
        fail "$name, with the wrong message"
        cat log
    fi
}

works "only the CPU header" "$cpuOn" "$cpu" "$useCpu"
# "main" is now the CPU version
if ! nm main > symbols; then fail "nm"; fi
if grep -qi gpu symbols; then fail "GPU code in the CPU version"; fi
if grep -Eqi 'opengl|gpu|(^|[^a-z])w?gl[A-Z]' "$root/si_normalmap.h"; then fail "si_normalmap.h mentions OpenGL"; fi

works "GPU header without its implementation" "$cpuOn" "$gpu" "$useCpu"
nm main > symbols
if grep -qi gpu symbols; then fail "GPU code without SI_NORMALMAP_GPU_IMPLEMENTATION"; fi

works "only the GPU header" "$gpuOn" "$gpu" "$useGpu"
works "GPU header with both defines" "$cpuOn" "$gpuOn" "$gpu" "$useGpu"
works "both headers, CPU first" "$cpuOn" "$cpu" "$gpuOn" "$gpu" "$useGpu"
works "both headers, defines first" "$gpuOn" "$cpuOn" "$cpu" "$gpu" "$useGpu"
works "both headers, GPU first" "$cpuOn" "$gpuOn" "$gpu" "$cpu" "$useGpu"
works "CPU header without its implementation first" "$cpu" "$gpuOn" "$gpu" "$useGpu"
works "CPU header last, with its define" "$gpuOn" "$gpu" "$cpuOn" "$cpu" "$useGpu"
works "both headers without implementations first" "$cpu" "$gpu" "$gpuOn" "$gpu" "$useGpu"
works "everything twice" "$gpuOn" "$gpu" "$cpu" "$gpu" "$cpu" "$useGpu"
works "static" "#define SI_NORMALMAP_STATIC" "#if defined(__GNUC__)" '#pragma GCC diagnostic ignored "-Wunused-function"' "#endif" \
    "$gpuOn" "$gpu" "$useGpu"

# The implementations in one file, and normal includes in another
printf '%s\n' "$gpuOn" "$gpu" > implementation.c
printf '%s\n' "$cpu" "$gpu" "$useGpu" > main.c
$CC -Wall -Wextra -Werror -I "$root" implementation.c main.c -o main -lm && ./main || fail "two files"

mkdir alone old
cp "$root/si_normalmap_gpu.h" alone
cp "$root/si_normalmap_gpu.h" old
sed 's/^#define SINM_VERSION_MINOR .*/#define SINM_VERSION_MINOR 0/' "$root/si_normalmap.h" > old/si_normalmap.h
stops "si_normalmap.h is missing" "also needs si_normalmap.h" alone
stops "si_normalmap.h is too old" "needs si_normalmap.h 2.1" old

if [ "$failures" -gt 0 ]; then
    echo "FAILED"
    exit 1
fi
echo "passed, $CC"
