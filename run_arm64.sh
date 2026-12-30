#!/bin/sh
set -eu
SRC=/sdcard/ClusterBall
case "${1:-}" in ''|--*) ;; *) SRC=$1; shift ;; esac
export CXX="${CXX:-clang++}"
command -v "$CXX" >/dev/null 2>&1 || { echo "missing $CXX: run 'pkg install clang'"; exit 2; }
command -v timeout >/dev/null 2>&1 || { echo "missing timeout: run 'pkg install coreutils'"; exit 2; }
[ -f "$SRC/tests/test_thetest_files.cpp" ] || { echo "missing $SRC/tests/test_thetest_files.cpp (run termux-setup-storage if /sdcard is unreadable)"; exit 2; }
OUT="$HOME/clusterball-build"
mkdir -p "$OUT"
cd "$SRC"
echo "arch=$(uname -m) compiler=$("$CXX" --version | head -n 1)"
"$CXX" -std=c++17 -O2 -I. src/core/*.cpp src/cal/*.cpp tests/test_thetest_files.cpp -pthread -o "$OUT/test_thetest_files"
exec "$OUT/test_thetest_files" "$@"