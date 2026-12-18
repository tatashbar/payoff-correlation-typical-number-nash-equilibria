#!/usr/bin/env bash
# Rerun the programs in a fresh directory and compare with the saved outputs in results/.
# Never overwrites the distributed files.
# Usage: bash replay.sh [quick|full|foundation|analysis|counts|local|dual|branch|gaussian|predictors]
# The gaussian target (also part of full) needs GAUSSIAN_DIR = a checkout of
# https://github.com/tatashbar/typical-number-nash-equilibria-gaussian-games at tag v1.1.
set -euo pipefail
cd -- "$(dirname -- "$0")"
root="$PWD"
mode=${1:-quick}
if [[ $# -gt 1 || ! "$mode" =~ ^(quick|full|foundation|analysis|counts|local|dual|branch|gaussian|predictors)$ ]]; then
    echo "Usage: bash replay.sh [quick|full|foundation|analysis|counts|local|dual|branch|gaussian|predictors]" >&2
    exit 2
fi
out=$(mktemp -d)
out=$(cd "$out" && pwd)
echo "New results are in $out"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
export MPFR_LIBS="${MPFR_LIBS:--l:libmpfr.so.6}"
export MPLCONFIGDIR="$out/mpl"
mkdir -p "$out"/{foundation,dual,mpl,counts}

# Byte comparison that ignores CR line ends and the line naming the MPFR release
# (the enclosures do not depend on the release, since MPFR rounds correctly).
same_ignoring_mpfr() {
    cmp -s <(tr -d '\r' < "$1" | grep -v '^MPFR ') <(tr -d '\r' < "$2" | grep -v '^MPFR ')
}
verify_branch() {
    echo "Checking the continuation intervals"
    bash code/branch/check.sh > "$out/branch.txt" 2>&1 || { tail -20 "$out/branch.txt" >&2; return 1; }
    grep -F 'PASS 83 patches, 1992 nodes, 82 joins, 4 anchors.' "$out/branch.txt"
}
verify_gaussian() {
    echo "Rerunning the programs of the Gaussian paper, version 1.1"
    if [[ -z ${GAUSSIAN_DIR:-} ]]; then
        echo "Set GAUSSIAN_DIR to a checkout of the Gaussian repository at tag v1.1:" >&2
        echo "  git clone --branch v1.1 https://github.com/tatashbar/typical-number-nash-equilibria-gaussian-games gaussian-v1.1" >&2
        return 1
    fi
    local src
    src=$(cd "$GAUSSIAN_DIR" && pwd)
    (cd "$src" && sha256sum --quiet -c "$root/gaussian/gaussian_v11.sha256")
    mkdir -p "$out/gaussian"
    cp -R "$src/code" "$src/results" "$src/run_all.sh" "$out/gaussian/"
    (
      cd "$out/gaussian"
      bash run_all.sh || true
      rc=0
      for k in gauss exterior rs_root scalar local figure; do
          if same_ignoring_mpfr "results/$k.txt" "results_rerun/$k.txt"; then echo "$k: same"; else echo "$k: DIFFERS"; rc=1; fi
      done
      # verify.txt carries progress lines printed from inside an OpenMP loop; their order may change.
      if cmp -s <(tr -d '\r' < results/verify.txt | grep -v 'vertex group') <(tr -d '\r' < results_rerun/verify.txt | grep -v 'vertex group'); then
          echo "verify: same (progress lines ignored)"; else echo "verify: DIFFERS"; rc=1; fi
      if cmp -s <(tr -d '\r' < results/curve.tex) <(tr -d '\r' < results_rerun/build/curve.tex); then echo "curve.tex: same"; else echo "curve.tex: DIFFERS"; rc=1; fi
      exit $rc
    ) | tee "$out/gaussian_replay.txt"
}
compare_diagnostic() {
    local file=$1
    if cmp -s <(tr -d '\r' < "$out/$file") <(tr -d '\r' < "results/$file"); then
        echo "Identical $file"
    else
        echo "Review platform-dependent difference in $file" >&2
    fi
}
verify_foundation() {
    echo "Recomputing the mean, transfer, pair, upper, finite-game and window checks, scan and figure"
    (
      cd "$out/foundation"
      export OMP_NUM_THREADS=1
      for k in mean_identities separation transfer_checks pair_check upper_check small_game check_window continuation figure signed_figure; do
          python3 -I -B "$root/code/foundation/$k.py" > "$k.txt"
      done
    )
    for f in "$out"/foundation/*; do
        [[ -f "results/foundation/${f##*/}" ]] && compare_diagnostic "foundation/${f##*/}"
    done
    return 0
}
verify_analysis() {
    echo "Verifying symbolic identities, analytical diagnostics and the saved dual intervals"
    for k in signed_transfer hard_pair check_negative quality_sparse endpoint_modes endpoint_numeric third_diagnostic sparse_fine; do
        python3 -I -B "code/$k.py" > "$out/$k.txt"
        compare_diagnostic "$k.txt"
    done
    python3 -I -B code/dual/dual_check.py results/dual/dual_intervals.txt | tee "$out/dual/verification.txt"
    cmp <(tr -d '\r' < "$out/dual/verification.txt") <(tr -d '\r' < results/dual/verification.txt)
    # verify_dual.py imports a module from its own folder, so it runs without -I.
    python3 -B code/dual/verify_dual.py > "$out/dual/diagnostic.txt"
    compare_diagnostic dual/diagnostic.txt
    python3 -I -B code/dual/dual.py > "$out/dual/exploratory_grid.txt"
    compare_diagnostic dual/exploratory_grid.txt
}
verify_counts() {
    echo "Running the programs of code/counts (zero-sum checks and the certificates at identical payoffs)"
    for f in code/counts/*.py; do
        name=$(basename "$f" .py)
        echo "Running $name"
        python3 -I -B "$f" > "$out/counts/$name.txt"
        case "$name" in
            # exact symbolic or rational output: must agree byte for byte (line ends ignored)
            algebra|cap|total_cap|edge_check|check_tower)
                cmp <(tr -d '\r' < "results/counts/$name.txt") <(tr -d '\r' < "$out/counts/$name.txt") ;;
            *) compare_diagnostic "counts/$name.txt" ;;
        esac
    done
}
verify_local() {
    echo "Rebuilding the root, response and determinant obstruction enclosures"
    bash code/foundation/check.sh > "$out/foundation/response.txt"
    bash code/foundation/check_obstruction.sh > "$out/foundation/obstruction.txt"
    grep -F 'PASS:' "$out/foundation/response.txt"
    grep -F 'PASS:' "$out/foundation/obstruction.txt"
    for f in response obstruction; do same_ignoring_mpfr "$out/foundation/$f.txt" "results/foundation/$f.txt"; done
    same_ignoring_mpfr "$out/foundation/response.txt" results/local_check.txt
    same_ignoring_mpfr "$out/foundation/obstruction.txt" results/obstruction.txt
}
verify_dual() {
    echo "Recomputing the interval covariances and rational curvature checks"
    bash code/dual/dual.sh "$root/code/foundation" "$out/dual" | tee "$out/dual/replay.txt"
    cmp "$out/dual/dual_intervals.txt" results/dual/dual_intervals.txt
}
verify_predictors() {
    echo "Regenerating optional continuation proposals"
    mkdir -p "$out/predictors"
    (
        cd "$out/predictors"
        export OMP_NUM_THREADS=1
        # The predictor scripts import a module from their own folder, so they run without -I.
        python3 -B "$root/code/branch/predictors/seeds.py" > seeds.txt
        python3 -B "$root/code/branch/predictors/extra.py" > extra.txt
        cat extra.dat path_seeds.dat > proposed.dat
        if cmp -s proposed.dat "$root/code/branch/all.dat"; then
            echo "Identical branch proposals"
        else
            echo "Proposals differ. Use the distributed all.dat for the certificate." >&2
        fi
    )
}
case "$mode" in
    quick) verify_foundation; verify_analysis; verify_counts ;;
    full)
        verify_foundation
        verify_analysis
        verify_counts
        verify_local
        verify_dual
        verify_branch
        verify_gaussian
        verify_predictors
        ;;
    foundation) verify_foundation ;;
    analysis) verify_analysis ;;
    counts) verify_counts ;;
    local) verify_local ;;
    dual) verify_dual ;;
    branch) verify_branch ;;
    gaussian) verify_gaussian ;;
    predictors) verify_predictors ;;
esac
echo "Passed $mode. New results are in $out"
