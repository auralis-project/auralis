#!/usr/bin/env bash
# Build libauralis with g++ or clang++ into auralis/lib/linux-<arch>/, where Python finds it.
set -euo pipefail
cd "$(dirname "$0")"
if [ "$(uname -s)" != Linux ]; then
  echo "Auralis requires Linux" >&2
  exit 1
fi

CXX="${CXX:-}"
if [ -z "$CXX" ]; then
  if command -v g++ >/dev/null 2>&1; then CXX=g++;
  elif command -v clang++ >/dev/null 2>&1; then CXX=clang++;
  else echo "No C++ compiler found (g++ or clang++)." >&2; exit 1; fi
fi

ARCH="$(uname -m)"
case "$ARCH" in
  amd64|x64|x86_64) ARCH=x86_64 ;;
  arm64|aarch64) ARCH=aarch64 ;;
esac

# AURALIS_LIB_DIR (absolute) redirects the output, as the pip build does
OUT_DIR="${AURALIS_LIB_DIR:-../auralis/lib/linux-${ARCH}}"
mkdir -p "$OUT_DIR"
OUT="$OUT_DIR/libauralis.so"

OUT_TMP="$(mktemp -d)"
trap 'rm -rf "$OUT_TMP"' EXIT
set -x
# the grid builder must reproduce the Python reference bit for bit: no FMA contraction
"$CXX" -O3 -std=c++17 -fPIC -pthread -ffp-contract=off \
  -c src/aur_grid.cpp -o "$OUT_TMP/aur_grid.o"
# the CPU solver must match the CUDA emulation bit for bit: aarch64 compilers contract a*b+c
# into FMA by default (x86-64 does not without -mfma), so contraction is off here too
"$CXX" -O3 -std=c++17 -shared -fPIC -pthread -ffp-contract=off \
  src/aur_native.cpp "$OUT_TMP/aur_grid.o" -o "$OUT"
set +x
echo "OK -> $OUT"
