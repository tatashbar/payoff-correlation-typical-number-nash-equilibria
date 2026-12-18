#!/usr/bin/env bash
# Verify the independent root, the derivative signs and the claimed enclosures.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
"${PYTHON:-python3}" -I -B gauss_check.py
"${CXX:-g++}" -O3 -std=c++17 -fno-fast-math -ffp-contract=off \
    response.cpp ${MPFR_LIBS:--l:libmpfr.so.6} -o "$work/response"
"$work/response"
