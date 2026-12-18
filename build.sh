#!/usr/bin/env bash
# Three clean passes of pdfLaTeX on paper/; on success the PDF is placed beside the source.
set -euo pipefail
cd -- "$(dirname -- "$0")/paper"
name=payoff_correlation_typical_number_nash_equilibria
work=$(mktemp -d)
work=$(cd "$work" && pwd)
echo "Building in $work"
trap 'if [[ $? == 0 ]]; then rm -rf -- "$work"; else echo "Build logs retained at $work" >&2; fi' EXIT
command -v pdflatex >/dev/null
# Support read-only Debian TeX installations without a prebuilt local format.
if ! kpsewhich pdflatex.fmt >/dev/null 2>&1 && [[ -d /usr/share/texlive/texmf-dist/tex && -f /usr/share/texmf/fonts/map/dvips/lm/lm-ec.map ]]; then
    dist=/usr/share/texlive/texmf-dist
    texmf=/usr/share/texmf
    export TEXMF="$texmf:$dist"
    export TEXINPUTS=".:$texmf/tex//:$dist/tex//:"
    export TEXFORMATS="$work:"
    export TEXFONTMAPS="$work:"
    export TFMFONTS="$texmf/fonts/tfm//:$dist/fonts/tfm//:"
    export T1FONTS="$texmf/fonts/type1//:$dist/fonts/type1//:"
    export ENCFONTS="$texmf/fonts/enc//:$dist/fonts/enc//:"
    cat "$dist"/fonts/map/dvips/amsfonts/*.map "$texmf"/fonts/map/dvips/lm/lm-{ec,math,rm,ts1}.map > "$work/pdftex.map"
    (cd "$work" && pdftex -ini -etex -interaction=nonstopmode -halt-on-error -progname=pdflatex -jobname=pdflatex pdflatex.ini > init.log)
fi
for pass in 1 2 3; do
    echo "pdfLaTeX pass $pass"
    pdflatex -file-line-error -interaction=nonstopmode -halt-on-error \
        -output-directory="$work" "$name.tex" > "$work/pass-$pass.log" || { tail -35 "$work/pass-$pass.log" >&2; exit 1; }
done
if grep -E 'undefined references|undefined citations|multiply defined|Rerun to get cross-references right|Overfull|Citation .* undefined|Missing character:' "$work/$name.log"; then
    echo "Review the final TeX log before using this build." >&2
    exit 1
fi
cp "$work/$name.pdf" "$name.pdf"
echo "Compiled $name.pdf"
