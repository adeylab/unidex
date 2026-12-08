#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

ENV_PREFIX="${UNIDEX_ENV:-/home/groups/ravnica/env/unidex}"

BUILD_TYPE="${1:-Release}"

JOBS="${BUILD_JOBS:-4}"

if [[ ! -x "$ENV_PREFIX/bin/cmake" ]]; then
    echo "ERROR: UniDex build environment not found"
    echo "$ENV_PREFIX"
    exit 1
fi

export PATH="$ENV_PREFIX/bin:$PATH"

export PKG_CONFIG_LIBDIR="$ENV_PREFIX/lib/pkgconfig:$ENV_PREFIX/share/pkgconfig"

unset PKG_CONFIG_PATH

echo "=== UniDex build ==="
echo "Source:       $ROOT"
echo "Environment:  $ENV_PREFIX"
echo "Build type:   $BUILD_TYPE"
echo "Build jobs:   $JOBS"

echo
echo "=== Dependencies ==="

for LIB in htslib libdeflate zlib
do
    echo "$LIB: $(pkg-config --modversion "$LIB")"
done

echo
echo "=== Configure ==="

cmake \
    -S "$ROOT" \
    -B "$ROOT/build" \
    -G Ninja \
    -DCMAKE_MAKE_PROGRAM="$ENV_PREFIX/bin/ninja" \
    -DCMAKE_CXX_COMPILER=/usr/bin/g++ \
    -DCMAKE_PREFIX_PATH="$ENV_PREFIX" \
    -DCMAKE_BUILD_TYPE="$BUILD_TYPE" \
    -DCMAKE_BUILD_RPATH="$ENV_PREFIX/lib" \
    -DCMAKE_INSTALL_RPATH="$ENV_PREFIX/lib" \
    -DCMAKE_EXE_LINKER_FLAGS="-L$ENV_PREFIX/lib" \
    -DCMAKE_INSTALL_PREFIX="$ROOT" \
    -DBUILD_TESTING=ON

echo
echo "=== Compile ==="

cmake --build "$ROOT/build" \
    --parallel "$JOBS"

echo
echo "=== Test ==="

ctest \
    --test-dir "$ROOT/build" \
    --output-on-failure

echo
echo "=== Install ==="

cmake --install "$ROOT/build"

echo
echo "=== Executable ==="

"$ROOT/bin/unidex" --version
"$ROOT/bin/unidex" --build-info

echo
echo "BUILD=PASS"
