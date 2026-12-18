#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
python3 -I -B gauss_check.py
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
"${CXX:-g++}" -std=c++17 -O3 -fno-fast-math -ffp-contract=off -fopenmp certify.cpp ${MPFR_LIBS:--l:libmpfr.so.6} -o "$tmp"/verify
OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}" "$tmp"/verify
