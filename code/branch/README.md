# Verification of the scalar path

Run the following command inside this directory.

    bash check.sh

The run uses Bash, mktemp, a C++17 compiler with OpenMP (g++ by default;
set CXX to change it), GNU linker support for the -l:libmpfr.so.6 syntax
(or set MPFR_LIBS, e.g. "-lmpfr -lgmp"), MPFR 4 and Python 3
with its standard library. A suitable Linux setup has GCC, libgomp,
libmpfr6 and libmpfr-dev. The verifier prefers mpfr.h and also supports
the standard 64-bit Linux MPFR 4 ABI with the runtime library alone.
Use IEEE binary64 round-to-nearest with subnormals enabled, no fast-math,
no extended evaluation and no fused multiply-add contraction. The
compiler flags are in check.sh. The reference run used GNU/Linux x86-64,
GCC 14.2.0, MPFR 4.2.2 and Python 3.12.16. It took about 4 minutes
15 seconds with eight OpenMP threads. Set OMP_NUM_THREADS to change
the thread count. The leftmost patch [-0.600, -0.595] passes with about
1 percent margin (the residual check reaches 0.990 of its threshold);
an interval library with wider transcendental endpoints than MPFR (for
example a replay without MPFR) can fail there.

gauss_check.py verifies gl.hpp using integer Legendre recurrence,
rational bounds on the weights and a byte-for-byte comparison to
the generated tables. The C++ verifier reads all.dat, checks the
interval cover, evaluates 51 integral enclosures at each of 1,992
nodes, and tests the inequalities in the continuation proof.
path.cpp contains the interval and quadrature kernel. certify.cpp
implements the disk, interpolation, contraction, derivative, join
and anchor checks. The three nonzero anchors use the binary64 centers
from code/foundation/obstruction.cpp. The independent anchor uses the
D=1 entries of results/foundation/response.txt. Those
enclosures enter only in identifying the branch. The singular
solution close to the zero-sum endpoint is treated analytically.

A successful run ends with

    PASS 83 patches, 1992 nodes, 82 joins, 4 anchors.

Each 'nodes' line lists the endpoints in thousandths. Each 'P' line
reports the left endpoint in thousandths, the preconditioner norm,
second derivative bound, proposal mismatch, preconditioned residual,
linearization defect, contraction constant and image radius. Each 'D'
line reports the stationary slope range and upper bounds for its second
derivative and the support derivative, then the derivative error and
upper bounds for sigma and the signed sufficient criterion. All printed
decimals except exact integer identifiers are rounded diagnostics.
The tests use full interval endpoints.

## Optional proposal generation

The original proposals are supplied in all.dat. The proof needs no
trust in their origin. In each patch the integer endpoint pair in
thousandths is followed by 24 rows of hexadecimal floating-point
numbers in order of increasing correlation. The coordinates are
s, t, v, lambda, chi, eta.

To generate alternative proposals in the predictors subdirectory,
run the commands below. The exploratory scripts used NumPy 2.3.5
and SciPy 1.17.0. The last bits of a numerical optimizer can vary
across builds and libraries. To test new proposals copy the verification
directory, replace all.dat in the copy, then rerun check.sh.

    cd predictors
    python3 seeds.py
    python3 extra.py
    cat extra.dat path_seeds.dat > proposed.dat

The proposal scripts adapt code/foundation/continuation.py.
The interval core, Gauss table and table verification adapt the code of
the Gaussian paper's repository, distributed under the MIT terms
reproduced in LICENSE.
