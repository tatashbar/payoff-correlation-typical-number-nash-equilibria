# Payoff Correlation and the Typical Number of Nash Equilibria

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Tohid Atashbar. Version 1.0, 17 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25363143 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25363144

## What this is

A paper (`paper/payoff_correlation_typical_number_nash_equilibria.pdf`, with its LaTeX source `paper/payoff_correlation_typical_number_nash_equilibria.tex`, one file with the reference list inside, and its one figure `paper/signed_comparison.pdf`), the programs behind its computer-assisted steps and its numerical checks, and their saved outputs.

- `paper/`: the paper, its source and its figure.
- `code/`: the programs (C++17 with GNU MPFR, and Python 3).
- `results/`: the saved output of each program from the recorded runs.
- `gaussian/`: the SHA-256 values of the files of the Gaussian paper's repository at version 1.1, used by the `gaussian` target to check a checkout of that repository before rerunning its programs. No file of that repository is copied here.
- `replay.sh`, `build.sh`, `requirements.txt`: the numerical replay by target, the typesetting of the paper and the pinned Python packages.

## What the paper proves

Consider an n-action bimatrix game whose cells are independent and whose two payoffs in each cell are standard Gaussian with correlation r (r = -1 is zero sum, r = 1 identical payoffs). N_n(r) counts all pure and mixed Nash equilibria. Statement numbers are those of version 1.0.

1. **Theorems 4 and 5 (the mean).** The exponent beta(r) of E N_n(r) on [-1,1], with a unique symmetric maximizer, beta(0) = 0.2816443825 and slope 0.1280358894 at zero; beta(1) = 0.36163.... It agrees with the annealed calculation of Berg and Weigt (1999). *Status: proved in the text.*
2. **Theorem 1 (growth and separation).** For each fixed -1 < r <= 1 the count grows exponentially with high probability, and (1/n) log N_n stays a fixed amount below beta(r); the positive lower bound is uniform on [0,1]. *Status: proved in the text, without computer assistance and without hypothesis (H).*
3. **Theorem 33 (near zero sum).** With eta = 1 + r and eta small but fixed, the log count per action is eta/2 - eta^2/4 + O(eta^3) with high probability, and a uniformly chosen equilibrium of a game drawn first has support share 1/2 - eta/2 + O(eta^2) with high probability. The constants in the O-terms are not computed (iterated limits: first n, then eta). **Theorem 9:** for sequences r_n -> -1, the critical mean in the window n(1 + r_n) = O(1) and the localization of all equilibria. *Status: proved in the text.*
4. **Theorem 38 and Corollary 43 (small supports at r >= 0).** The exponent of the number of equilibria with support fraction p, through order p as p decreases, uniformly up to identical payoffs. **Theorem 39:** linear supports for every sequence r_n -> 1, including r_n = 1. **Proposition 11:** pure equilibria near identical payoffs. *Status: proved in the text.*
5. **Theorem 2 (local typical rate) and Theorem 26 (summable tails).** Near r = 0, (1/n) log N_n converges to the value of a stationary branch, and the game-first support fraction converges; the slope at zero is 0.12867234 to eight digits (enclosure 0.12867233720 < s'(0) < 0.12867233721). *Status: conditional on hypothesis (H) = computer-assisted results proved in the Gaussian paper (its Lemma 4, Theorem 5 and Lemmas 10-11, with its exterior comparisons), and computer assisted (Theorem 17, `response.cpp`). The radius of the neighborhood is not computed.*
6. **Theorem 46 (stationary branch on [-0.60, 1]).** The stationary value is increasing and strictly concave and the candidate support share is decreasing; a signed determinant test holds along the branch. This is a statement about the equations, not about the count. *Status: computer assisted (`certify.cpp`, `path.cpp`).*
7. **Propositions 45 and 48.** Determinant-test obstructions and strict local curvature of an optimized upper test, at the three points r = -9/20, -1/4, 2/5 only. *Status: computer assisted; these two tests are certified at these three points only (the branch properties of Theorem 46 hold on all of [-0.60, 1]).*

Identifying the stationary value with the typical rate on the whole interval needs further global inequalities (Section 26); it is open.

## The other two texts

- **The Typical Number of Nash Equilibria in Gaussian Bimatrix Games** (independent Gaussian payoffs, the case r = 0; computer-assisted proof that the typical rate is s_* in (0.27724911574, 0.27724911592)): https://github.com/tatashbar/typical-number-nash-equilibria-gaussian-games , DOI https://doi.org/10.5281/zenodo.25341317 (all versions).
- **Finite-Variance Universality for the Typical Number of Nash Equilibria** (independent payoffs from a general law with finite variance compared with a smoothed Gaussian integral): https://github.com/tatashbar/finite-variance-universality-nash-equilibria , DOI https://doi.org/10.5281/zenodo.25362771 (all versions).

## Programs

Run every command from the top folder of the repository: `bash replay.sh TARGET`. Each run writes to a new temporary directory, prints its name and never overwrites the files in `results/`. The default target is `quick` (= `foundation` then `analysis`); `full` runs all targets.

| Target | What it computes and checks | Kind | Statements |
|---|---|---|---|
| `foundation` | `code/foundation/*.py`: the mean and separation identities (`separation.py`, exact rational arithmetic), transfer, pair and upper checks, finite games, the critical-window recurrence, the 161-point continuation scan, Figure 1 and the table of three tests (`continuation.py`, `signed_figure.py`) | exact arithmetic for `separation.py` (a proof of the finite inequalities of Corollary 8 and Section 4.2); the rest floating point (tests) | Sections 2-6, 23 |
| `analysis` | `code/*.py`: signed transfer, pair, negative-correlation, quality, endpoint, third-order and sparse diagnostics; `code/dual/dual_check.py` checks the saved dual intervals by rational arithmetic; `verify_dual.py` and `dual.py` are floating-point diagnostics | symbolic identities (exact), floating-point tests, and the rational check of the saved intervals | Sections 7-22, 25 |
| `local` | `code/foundation/response.cpp` and `obstruction.cpp`: the scalar root and its responses at r = 0, and the three obstruction roots | interval arithmetic (GNU MPFR) with error bounds proved in the text | Theorem 17, Proposition 45 |
| `dual` | `code/dual/dual_moments.cpp` with `dual_check.py`: interval covariances and the two constrained Hessians at each of the three roots, by exact rational pivots | interval arithmetic and rational arithmetic | Proposition 48 |
| `branch` | `code/branch/certify.cpp` with `path.cpp`, `gauss_check.py` and the fixed proposals `all.dat`: 83 patches, 1,992 nodes, 82 joins, 4 anchors ([guide](code/branch/README.md)) | interval arithmetic | Theorem 46 |
| `gaussian` | reruns the programs of the Gaussian paper (version 1.1) from a checkout of its repository and compares every output with that repository's saved results | interval arithmetic (that paper's certificates) | hypothesis (H) |
| `predictors` | `code/branch/predictors/`: regenerates the numerical proposals and compares them with `all.dat`; the certificate always uses the distributed `all.dat`, whose accuracy it checks itself | floating point | none (optional) |

Figure 1 (`results/foundation/signed_comparison.pdf`, also `paper/signed_comparison.pdf`) and the table in Section 23 (`results/foundation/comparison_rows.tex`) are generated together by `code/foundation/signed_figure.py` from the CSV written by `code/foundation/continuation.py`. The older plot `determinant_tests.pdf` from `code/foundation/figure.py` is kept for provenance and is not used in the paper. The `foundation` run writes all these files under `foundation/` in the new output directory.

**Commands.**

```bash
sha256sum --quiet -c MANIFEST.sha256                 # check the distributed files
python3 -m venv .venv && source .venv/bin/activate     # optional
python3 -m pip install -r requirements.txt
bash replay.sh quick
OMP_NUM_THREADS=4 bash replay.sh local
OMP_NUM_THREADS=4 bash replay.sh dual
OMP_NUM_THREADS=8 bash replay.sh branch
git clone --branch v1.1 https://github.com/tatashbar/typical-number-nash-equilibria-gaussian-games gaussian-v1.1
GAUSSIAN_DIR=gaussian-v1.1 bash replay.sh gaussian
```

**Requirements.** 64-bit x86 GNU/Linux (or WSL) with Bash, coreutils, diffutils, grep, sed, g++ with C++17 and OpenMP, the GNU linker, GNU MPFR 4 (the scripts link `-l:libmpfr.so.6` by default; with the development libraries set `export MPFR_LIBS="-lmpfr -lgmp"`; set `CXX` for another compiler), Python 3 with NumPy, SciPy, SymPy and Matplotlib (versions pinned in `requirements.txt`), and pdfLaTeX for the PDF. Use a Python installation or virtual environment that exposes these packages to isolated mode (`python3 -I`). `verify_dual.py` and the two predictor scripts import a module from their own folder and are therefore run without `-I`.

**Arithmetic model.** IEEE binary64 with rounding to nearest, gradual underflow and correctly rounded square roots; directed MPFR elementary functions; a long double significand of at least 64 bits for the independent local and global verification; no fast math, no reassociation, no contraction (the scripts compile with `-fno-fast-math -ffp-contract=off`). The interval programs establish the stated inequalities under this model and the error bounds proved in the paper; they do not check the probabilistic arguments, the symbolic reductions or the error proofs.

**Comparisons.** The `local` and `gaussian` targets compare outputs with the saved files after removing the line that names the MPFR release (the recorded run used MPFR 4.2.2; the enclosures do not depend on the release, since MPFR rounds correctly). In the `gaussian` target, `verify.txt` contains progress lines (`vertex group at ...`) printed from inside an OpenMP loop; their order can change between runs, so they are ignored in the comparison. Floating-point diagnostics (`foundation`, `analysis`, `predictors`) can differ in the last digits between library versions; the script reports such files as "Review platform-dependent difference" without stopping.

**Recorded runs and times.** 64-bit GNU/Linux on x86-64, Python 3.12, GNU g++ 14.2 with C++17 and OpenMP, MPFR 4.2.2: the branch certificate took about 4 minutes 15 seconds on eight threads and the Gaussian suite about 6 minutes; each obstruction run takes several minutes on one core. The branch certificate has little slack on its leftmost patch [-0.600, -0.595] (the residual check reaches 0.990 of its threshold in the recorded run), so a replay with an interval library less sharp than MPFR, such as a stand-in for MPFR, can stop there; on Windows with such a stand-in it did. A rerun of the `quick`, `local` and `dual` targets on Windows 11 with Microsoft Visual C++ 2022 and a stand-in for MPFR reproduced the printed results (floating-point diagnostics up to their last digits); such a rerun shows reproducibility, not a certificate. There the `quick` target took between 10 and 50 minutes, depending on the load of the machine.

**Rebuild the PDF.** `bash build.sh` runs pdfLaTeX three times in a new directory on `paper/` and checks the log for undefined references and overfull boxes. It needs only standard packages (amsmath, amssymb, amsthm, booktabs, array, geometry, graphicx, hyperref, lmodern).

## Limits

- Gaussian payoffs, one correlation r within each cell, independence across cells.
- The typical rate is identified only near r = 0, on a neighborhood whose radius is not computed, and only under hypothesis (H), which rests on the computer-assisted certificates of the Gaussian paper. At a fixed correlation away from zero the existence and the value of the typical rate are open, and so are its global monotonicity and concavity.
- The interval proofs on [-0.60, 1] concern the stationary equations, not the count. The local curvature checks hold at three points only.
- The near-zero-sum expansions are iterated limits with constants that are not computed.
- The computer-assisted steps are not formal proofs. Some steps of the proofs are written in compressed form; they are listed in Section 27 of the paper. The proof is not machine-checked in full.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT. See [LICENSE](LICENSE). The programs adapted from the Gaussian paper's repository keep their MIT notices (`code/LICENSE`, `code/foundation/LICENSE`, `code/branch/LICENSE`).
