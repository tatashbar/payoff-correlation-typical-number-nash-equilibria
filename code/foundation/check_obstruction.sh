#!/usr/bin/env bash
# Verify the three isolated roots and the determinant-test obstruction.
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
"${PYTHON:-python3}" -I -B gauss_check.py
"${CXX:-g++}" -O3 -std=c++17 -fno-fast-math -ffp-contract=off \
    obstruction.cpp ${MPFR_LIBS:--l:libmpfr.so.6} -o "$work/obstruction"
for i in 1 2 3; do
    "$work/obstruction" "$i" > "$work/log$i" &
    pids[i]=$!
done
for i in 1 2 3; do
    wait "${pids[i]}" || { cat "$work/log$i"; exit 1; }
    cat "$work/log$i"
done
