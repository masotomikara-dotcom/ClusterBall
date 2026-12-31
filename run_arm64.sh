#!/bin/sh
set -eu
SRC="${CLUSTERBALL_SOURCE:-/sdcard/ClusterBall}"
if [ "${1:-}" != "" ] && [ -d "$1" ]; then
    SRC=$1
    shift
fi
CXX="${CXX:-clang++}"
command -v "$CXX" >/dev/null 2>&1 || { echo "missing $CXX: run 'pkg install clang'"; exit 2; }
command -v cmake >/dev/null 2>&1 || { echo "missing cmake: run 'pkg install cmake'"; exit 2; }
command -v git >/dev/null 2>&1 || { echo "missing git: run 'pkg install git'"; exit 2; }
OUT="$HOME/clusterball-build"
mkdir -p "$OUT"
cd "$HOME"
cmake -S "$SRC" -B "$OUT" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER="$CXX" -DCLUSTERBALL_BUILD_TESTS=ON -DCLUSTERBALL_BUILD_CLI=ON
cmake --build "$OUT" --target clusterball clusterball_domain_tests clusterball_session_tests -j2
ctest --test-dir "$OUT" --output-on-failure
exec "$OUT/clusterball" "$@"
