#!/usr/bin/env bash
# Three clean passes of pdfLaTeX on paper/; on success the PDF is placed beside the source.
# The script calls no other TeX program. With MiKTeX, pdfLaTeX is run with --disable-installer,
# so that no missing package is installed during the build.
set -euo pipefail
cd -- "$(dirname -- "$0")/paper"
name=payoff_correlation_typical_number_nash_equilibria
work=$(mktemp -d)
work=$(cd "$work" && pwd)
echo "Building in $work"
trap 'if [[ $? == 0 ]]; then rm -rf -- "$work"; else echo "Build logs retained at $work" >&2; fi' EXIT
command -v pdflatex >/dev/null
opts=()
if pdflatex --version 2>/dev/null | grep MiKTeX >/dev/null; then
    opts+=(--disable-installer)
fi
for pass in 1 2 3; do
    echo "pdfLaTeX pass $pass"
    pdflatex ${opts[@]+"${opts[@]}"} -file-line-error -interaction=nonstopmode -halt-on-error \
        -output-directory="$work" "$name.tex" > "$work/pass-$pass.log" || { tail -35 "$work/pass-$pass.log" >&2; exit 1; }
done
if grep -E 'undefined references|undefined citations|multiply defined|Rerun to get cross-references right|Overfull|Citation .* undefined|Missing character:' "$work/$name.log"; then
    echo "Check the final TeX log before using this build." >&2
    exit 1
fi
cp "$work/$name.pdf" "$name.pdf"
echo "Compiled $name.pdf"
