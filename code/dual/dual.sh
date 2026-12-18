#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
upstream=${1:?Pass the absolute path to the code/foundation directory}
out=${2:-$(mktemp -d)}
mkdir -p "$out"
echo "working in $out"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
python3 -I -B "$upstream/gauss_check.py"
sed '/^int main(/,$d' "$upstream/obstruction.cpp" > "$out/dual_base.hpp"
"${CXX:-g++}" -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-fast-math -I"$out" -I"$upstream" dual_moments.cpp ${MPFR_LIBS:--l:libmpfr.so.6} -o "$out/dual_moments"
"$out/dual_moments" > "$out/dual_intervals.txt"
python3 -I -B dual_check.py "$out/dual_intervals.txt"
