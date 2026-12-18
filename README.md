# Payoff Correlation and the Typical Number of Nash Equilibria

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Tohid Atashbar. Version 1.1, 17 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25363143 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25363144

## What this is

Version 1.1 adds to version 1.0 concentration of the log count for |r| < 1, the exact typical rate and support share near zero sum with their cubic and quadratic terms, the support sizes that attain the mean exponent, and computer-assisted bounds at identical payoffs, and it strengthens the empirical-law limit at the zero-sum boundary (Theorem 10) to quadratic Wasserstein convergence.

A paper (`paper/payoff_correlation_typical_number_nash_equilibria.pdf`, with its LaTeX source `paper/payoff_correlation_typical_number_nash_equilibria.tex`, one file with the reference list inside, and its one figure `paper/signed_comparison.pdf`), the programs behind its computer-assisted steps and its numerical checks, and their saved outputs.

- `paper/`: the paper, its source and its figure.
- `code/`: the programs (C++17 with GNU MPFR, and Python 3).
- `results/`: the saved output of each program from the recorded runs.
- `gaussian/`: the SHA-256 values of the files of the Gaussian paper's repository at version 1.1, used by the `gaussian` target to check a checkout of that repository before rerunning its programs. No file of that repository is copied here.
- `replay.sh`, `build.sh`, `requirements.txt`: the numerical replay by target, the typesetting of the paper and the pinned Python packages.

## What the paper proves

Consider an n-action bimatrix game whose cells are independent and whose two payoffs in each cell are standard Gaussian with correlation r (r = -1 is zero sum, r = 1 identical payoffs). N_n(r) counts all pure and mixed Nash equilibria and L_n = (1/n) log N_n. Statement numbers are those of version 1.1 (they differ from version 1.0).

1. **Theorems 5 and 6 (the mean).** The exponent beta(r) of E N_n(r) on [-1,1], with a unique symmetric maximizer, beta(0) = 0.2816443825 and slope 0.1280358894 at zero; beta(1) = 0.36163.... It agrees with the annealed calculation of Berg and Weigt (1999). *Status: proved in the text.*
2. **Theorem 1 (growth and separation).** For each fixed -1 < r <= 1 the count grows exponentially with high probability, and L_n stays a fixed amount below beta(r); the positive lower bound is uniform on [0,1]. *Status: proved in the text, without computer assistance and without hypothesis (H).*
3. **Theorems 17 and 18, Corollaries 19 and 20 (concentration).** For |r| <= r_* < 1, L_n - E L_n tends to zero almost surely and in every L^p, with inverse-power tails of every order and an exponential upper tail; E L_n is equicontinuous in r on compact subsets of (-1,1), and the growth bounds of Theorem 1 hold uniformly there. *Status: proved in the text, without computer assistance and without (H).*
4. **Theorem 2 (exact law near zero sum).** With epsilon = 1 + r, there is an epsilon_0 > 0 (the proof gives no numerical value) such that for each fixed 0 < epsilon < epsilon_0, L_n converges in probability, in every L^a and almost surely to s, with s = epsilon/2 - epsilon^2/4 + (29/48 - pi/4) epsilon^3 + O(epsilon^4); with high probability a uniformly chosen equilibrium of a game drawn first has support share within any fixed tolerance of p_s = 1/2 - epsilon/2 + (7/8 - pi/4) epsilon^2 + O(epsilon^3), and the empirical laws of its strategies and scores converge in quadratic Wasserstein distance. The constants in the O-terms are not computed. **Theorems 68 and 77:** the count on every window of support sizes p_1 + O(epsilon^2). **Theorem 10:** for sequences r_n -> -1, the critical mean in the window n(1 + r_n) = O(1) and the localization of all equilibria; **Corollary 78** relates the two limits. *Status: proved in the text, without computer assistance and without (H); no numerical value enters the proof of Theorem 2.*
5. **Theorem 51 and Corollary 52 (support sizes).** At fixed support fractions the typical count attains the exponent of the mean only at the fraction p_-(r) for r < 0, and at no interior fraction for r >= 0; with probability tending to one every equilibrium has support fraction a fixed amount below the largest fraction at which the mean exponent is nonnegative. **Theorem 44, Theorem 45 and Corollary 49 (small supports at r >= 0):** the exponent through order p as the support fraction p decreases, uniformly up to identical payoffs. **Proposition 12:** pure equilibria near identical payoffs. *Status: proved in the text.*
6. **Proposition 53 and Theorem 54 (identical payoffs).** Along every sequence r_n -> 1, no equilibrium uses at least 0.66 n actions except with exponentially small probability; L_n <= .3608 with exponentially high probability, while the exponent of the mean exceeds .3615. *Status: computer assisted (rational certificates `cap.py`, `total_cap.py`). The maximum of the certified objective is about .360765, so the bound .3608 has a margin of only about 3.5e-5.*
7. **Theorem 3 (local typical rate) and Theorem 31 (summable tails).** Near r = 0, L_n converges to the value of a stationary branch, and the game-first support fraction converges; the slope at zero is 0.12867234 to eight digits (enclosure 0.12867233720 < s'(0) < 0.12867233721). *Status: conditional on hypothesis (H) = computer-assisted results proved in the Gaussian paper (its Lemma 4, Theorem 5 and Lemmas 10-11, with its exterior comparisons), and computer assisted (Theorem 22, `response.cpp`). The radius of the neighborhood is not computed.*
8. **Theorem 56 (stationary branch on [-0.60, 1]).** The stationary value is increasing and strictly concave and the candidate support share is decreasing; a signed determinant test holds along the branch. This is a statement about the equations, not about the count. *Status: computer assisted (`certify.cpp`, `path.cpp`).*
9. **Propositions 55 and 58.** Determinant-test obstructions and strict local curvature of an optimized upper test, at the three points r = -9/20, -1/4, 2/5 only. *Status: computer assisted; these two tests are certified at these three points only (the branch properties of Theorem 56 hold on all of [-0.60, 1]).*

At other fixed correlations the existence of the typical rate is open; for |r| < 1, by Theorem 17, it is equivalent to the convergence of E L_n (Section 40).

## The other two texts

- **The Typical Number of Nash Equilibria in Gaussian Bimatrix Games** (independent Gaussian payoffs, the case r = 0; computer-assisted proof that the typical rate is s_* in (0.27724911574, 0.27724911592)): https://github.com/tatashbar/typical-number-nash-equilibria-gaussian-games , DOI https://doi.org/10.5281/zenodo.25341317 (all versions).
- **Finite-Variance Universality for the Typical Number of Nash Equilibria** (independent payoffs from a general law with finite variance compared with a smoothed Gaussian integral): https://github.com/tatashbar/finite-variance-universality-nash-equilibria , DOI https://doi.org/10.5281/zenodo.25362771 (all versions).

## Programs

Run every command from the top folder of the repository: `bash replay.sh TARGET`. Each run writes to a new temporary directory, prints its name and never overwrites the files in `results/`. The default target is `quick` (= `foundation`, `analysis`, then `counts`); `full` runs all targets.

| Target | What it computes and checks | Kind | Statements |
|---|---|---|---|
| `foundation` | `code/foundation/*.py`: the mean and separation identities (`separation.py`, exact rational arithmetic), transfer, pair and upper checks, finite games, the critical-window recurrence, the 161-point continuation scan, Figure 1 and the table of three tests (`continuation.py`, `signed_figure.py`) | exact arithmetic for `separation.py` (a proof of the finite inequalities of Corollary 9 and Section 4.2); the rest floating point (tests) | Sections 2-6, 26 |
| `counts` | `code/counts/*.py`: the rational certificates `cap.py` and `total_cap.py` (400 boxes for each of the two linear majorants of Proposition 53; 1,919 boxes, the tail bound and the mean trial of Theorem 54); the exact symbolic checks `algebra.py`, `edge_check.py` (Sections 31-35) and `check_tower.py` (Section 34); the floating-point diagnostics `check_conditional.py` (Section 8), `check_small.py`, `check_far.py` (Section 32) and `tilt.py` (the table of Appendix B) | rational arithmetic (certificates), exact symbolic identities, floating-point diagnostics | Proposition 53, Theorem 54; checks of algebra in Sections 8 and 31-35 |
| `analysis` | `code/*.py`: signed transfer, pair, negative-correlation, quality, endpoint, third-order and sparse diagnostics; `code/dual/dual_check.py` checks the saved dual intervals by rational arithmetic; `verify_dual.py` and `dual.py` are floating-point diagnostics | symbolic identities (exact), floating-point tests, and the rational check of the saved intervals | Sections 7, 10-24, 28 |
| `local` | `code/foundation/response.cpp` and `obstruction.cpp`: the scalar root and its responses at r = 0, and the three obstruction roots | interval arithmetic (GNU MPFR) with error bounds proved in the text | Theorem 22, Proposition 55 |
| `dual` | `code/dual/dual_moments.cpp` with `dual_check.py`: interval covariances and the two constrained Hessians at each of the three roots, by exact rational pivots | interval arithmetic and rational arithmetic | Proposition 58 |
| `branch` | `code/branch/certify.cpp` with `path.cpp`, `gauss_check.py` and the fixed proposals `all.dat`: 83 patches, 1,992 nodes, 82 joins, 4 anchors ([guide](code/branch/README.md)) | interval arithmetic | Theorem 56 |
| `gaussian` | reruns the programs of the Gaussian paper (version 1.1) from a checkout of its repository and compares every output with that repository's saved results | interval arithmetic (that paper's certificates) | hypothesis (H) |
| `predictors` | `code/branch/predictors/`: regenerates the numerical proposals and compares them with `all.dat`; the certificate always uses the distributed `all.dat`, whose accuracy it checks itself | floating point | none (optional) |

Figure 1 (`results/foundation/signed_comparison.pdf`, also `paper/signed_comparison.pdf`) and the table in Section 26 (`results/foundation/comparison_rows.tex`) are generated together by `code/foundation/signed_figure.py` from the CSV written by `code/foundation/continuation.py`. The older plot `determinant_tests.pdf` from `code/foundation/figure.py` is kept for provenance and is not used in the paper. The `foundation` run writes all these files under `foundation/` in the new output directory.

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

**Comparisons.** All byte comparisons ignore CR line ends, since Python on Windows writes CRLF. The exact outputs of `counts` (`algebra`, `cap`, `total_cap`, `edge_check`, `check_tower`) must agree byte for byte. The `local` and `gaussian` targets compare outputs with the saved files after removing the line that names the MPFR release (the recorded run used MPFR 4.2.2; the enclosures do not depend on the release, since MPFR rounds correctly). In the `gaussian` target, `verify.txt` contains progress lines (`vertex group at ...`) printed from inside an OpenMP loop; their order can change between runs, so they are ignored in the comparison. Floating-point diagnostics (`foundation`, `analysis`, `predictors` and the diagnostic programs of `counts`) can differ in the last digits between library versions; the script reports such files as "Review platform-dependent difference" without stopping.

**Recorded runs and times.** 64-bit GNU/Linux on x86-64, Python 3.12, GNU g++ 14.2 with C++17 and OpenMP, MPFR 4.2.2: the branch certificate took about 4 minutes 15 seconds on eight threads and the Gaussian suite about 6 minutes; on a Windows rerun with a stand-in for MPFR the `local` target took about 3.5 minutes for the response and about 10 minutes for the three obstruction runs in parallel, and `dual` about 5 minutes. The `counts` target took about one minute on Windows 11 with Python 3.11. The branch certificate has little slack on its leftmost patch [-0.600, -0.595] (the residual check reaches 0.990 of its threshold in the recorded run), so a replay with an interval library less sharp than MPFR, such as a stand-in for MPFR, can stop there; on Windows with such a stand-in it did. A rerun of the `quick`, `local` and `dual` targets on Windows 11 with Microsoft Visual C++ 2022 and a stand-in for MPFR reproduced the printed results (floating-point diagnostics up to their last digits); such a rerun shows reproducibility, not a certificate. There the `quick` target took between 10 and 50 minutes, depending on the load of the machine.

**Rebuild the PDF.** `bash build.sh` runs pdfLaTeX three times (with MiKTeX it passes `--disable-installer`, so that no package is installed during the build; it calls no other TeX program) in a new directory on `paper/` and checks the log for undefined references and overfull boxes. It needs only standard packages (amsmath, amssymb, amsthm, booktabs, array, geometry, graphicx, hyperref, lmodern).

## Limits

- Gaussian payoffs, one correlation r within each cell, independence across cells.
- The typical rate is identified near r = 0 under hypothesis (H), which rests on the computer-assisted certificates of the Gaussian paper, and without (H) on an interval 0 < 1 + r < epsilon_0 near zero sum. The size of neither interval is computed. At other fixed correlations the existence and the value of the typical rate are open, and so are its global monotonicity and concavity.
- The interval proofs on [-0.60, 1] concern the stationary equations, not the count. The local curvature checks hold at three points only.
- The constants in the near-zero-sum expansions are not computed; those of Theorem 39 are iterated limits.
- At identical payoffs the certified bound .3608 exceeds the maximum .360765 of the certified objective by only about 3.5e-5.
- The computer-assisted steps are not formal proofs. Some steps of the proofs are written in compressed form; they are listed in Section 41 of the paper. The proof is not machine-checked in full.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT. See [LICENSE](LICENSE). The programs adapted from the Gaussian paper's repository keep their MIT notices (`code/LICENSE`, `code/foundation/LICENSE`, `code/branch/LICENSE`).
