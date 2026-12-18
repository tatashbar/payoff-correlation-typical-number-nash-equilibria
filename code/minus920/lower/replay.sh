#!/bin/sh
# Invoke from any directory. Use an isolated build directory to protect logs.
set -eu
cd "$(dirname "$0")"
orig="$PWD"
build="$(mktemp -d)"
trap 'rm -rf "$build"' EXIT
cp ./*.py ./*.cpp anchor.txt "$build/"
cd "$build"
for j in envelope marginal boxes; do
    g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math "$j.cpp" -o "$j"
done
python3 -I -B table.py > table.log
./envelope 512 > moments512.log
./marginal > marginal.log
./boxes > boxes.log
python3 -I -B quad.py > quad.log
python3 -I -B verify.py > verify.log
cat table.log moments512.log marginal.log boxes.log quad.log verify.log
# quad.py and verify.py above assert the thresholds on the regenerated logs.
# The saved logs are compared for information; line ends are ignored.
for f in table.log moments512.log marginal.log boxes.log quad.log verify.log; do
    tr -d '\r' < "$f" > new.txt
    tr -d '\r' < "$orig/$f" > old.txt
    if cmp -s new.txt old.txt; then echo "Identical $f"; else echo "Review difference in $f" >&2; fi
done
# The list of unresolved boxes must agree byte for byte (line ends ignored).
tr -d '\r' < unresolved.csv > new.csv
tr -d '\r' < "$orig/unresolved.csv" > old.csv
cmp new.csv old.csv
echo "PASS saved CSV replay"
