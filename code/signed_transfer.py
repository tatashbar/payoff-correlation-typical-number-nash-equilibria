"""Independent finite algebra checks of the signed transfer argument.

No sampling or floating-point arithmetic. These checks do not verify
the analytic estimates or any continuation. Run with Python 3, SymPy
and assertions enabled.
"""
from itertools import combinations
from sympy import (Matrix, Rational as Q, zeros, eye, diag, I,
                   symbols, simplify, factor, expand)

if not __debug__:
    raise RuntimeError('Use Python without -O')


def unit(n, i, j):
    m = zeros(n)
    m[i, j] = 1
    return m


def skew(n, i, j):
    return unit(n, i, j) - unit(n, j, i)


def fro(a, b):
    return (a.T * b).trace()


def operator2(f):
    return Matrix.hstack(*[f(unit(2, i, j)).reshape(4, 1)
                           for i in range(2) for j in range(2)])


def doubled(upper, lower):
    base = zeros(2).row_join(upper).col_join(lower.row_join(zeros(2)))
    return diag(base, base)


S = Matrix([[0, 1], [1, 0]])
J = Matrix([[0, 1], [-1, 0]])
Om = diag(J, J)
r, kappa = symbols('r kappa')
alpha = diag(1, kappa)
abar = S * alpha * S
R = Matrix([[1, r], [r, 1]])
G = alpha * (R * S) * alpha


def ell(X):
    return S * X.multiply_elementwise(R) * S


def cell(D):
    return doubled(alpha * D * S, -D * S * alpha)


# The cell covariance factors into its symmetric and antisymmetric modes.
Ap = cell(eye(2))
An = cell(diag(1, -1))
assert Ap.T == -Ap and An.T == An


def mix(B, pos, neg):
    return ((1 + r) * pos * B * pos.T + (1 - r) * neg * B * neg.T) / 2


# Compare the skew operator to direct Gaussian minors in all coordinates.
# Rows in the copy have order l_1, l_2, m_1, m_2. Row i pairs with i xor 3.
def entry(i, k):
    return ((1, kappa, -kappa, -1)[i % 4] if k == (i ^ 3) else 0)


pairs = list(combinations(range(8), 2))
for k, l in pairs:
    B = skew(8, k, l)
    C = mix(B, Ap, An)
    assert (C + C.T).applyfunc(expand) == zeros(8)
    for i, j in pairs:
        minor = entry(i, k) * entry(j, l) - entry(i, l) * entry(j, k)
        assert expand(C[i, j] - R[i % 2, j % 2] * minor) == 0
print('PASS symbolic signed skew entries:', len(pairs) ** 2)

# One forward projection. LL and MM exchange with unit weights and LM
# terms exchange with coefficient of modulus |r|.
for k, l in combinations(range(4), 2):
    B = skew(4, k, l)
    C = mix(B, Om, diag(1, -1, 1, -1) * Om)
    expected = (1 if (k - l) % 2 == 0 else r) * Om * B * Om.T
    assert (C - expected).applyfunc(expand) == zeros(4)
print('PASS symbolic one-axis skew columns: 6')

# Arbitrary, possibly nonsymmetric derivative. Compare the full product
# with three reduced sectors and with the original density indices.
a, b, c, d = symbols('a b c d')
H = Matrix([[a, b], [c, d]])
K = doubled(-H.T, H)
assert K.T == -K
Bop = lambda Y: H * alpha * ell(Y) * alpha * H.T
Lop = lambda Y: H.T * ell(alpha * Y * alpha) * H
Eop = lambda Y: H * alpha * ell(Y) * abar * H
for row, col, op in [(0, 0, Lop), (2, 2, Bop), (2, 0, Eop)]:
    for i in range(2):
        for j in range(2):
            Y = unit(8, row + i, col + j)
            result = mix(Y, K * Ap, K * An)
            target = zeros(8)
            target[row:row + 2, col:col + 2] = op(unit(2, i, j))
            assert (result - target).applyfunc(expand) == zeros(8)
KK = Matrix(4, 4, lambda i, j: H[i // 2, j % 2] * H[j // 2, i % 2])
JJ = Matrix(4, 4, lambda i, j: G[i % 2, j % 2] *
            int(i // 2 == 1 - j % 2) * int(j // 2 == 1 - i % 2))
assert (KK * JJ - operator2(Eop)).applyfunc(expand) == zeros(4)
assert (operator2(Bop) - operator2(Eop)).subs({c: b, kappa: 1}) == zeros(4)
print('PASS symbolic sector reductions, arbitrary derivative and density')

# Nonorthogonal congruence, cyclic determinant and the complex Gram bound.
U = eye(8) + Matrix(8, 8, lambda i, j: Q((i + 1) * (j + 3), 17))
V = U.inv()
K0 = K.subs({a: -1, b: 2, c: 3, d: 4})
A0 = An.subs(kappa, Q(2, 3))
K1, A1 = U * K0 * U.T, V.T * A0 * V
assert K1 * A1 == U * K0 * A0 * V
# A skew matrix with explicit balanced factors of equal squared singular
# profiles. The two phase matrices have unit-modulus diagonal entries.
W = diag(1, I, -1, -I, 1, -I, -1, I)
T = diag(1, 1, 3, 3, 2, 2, 0, 0)
F, Z = W * T, T * diag(Om, Om) * W.T
B = F * Z
assert B.T == -B
assert (eye(8) + K1 * B).det() == (eye(8) + Z * K1 * F).det()
Y = Z * K1 * F
assert (Y.H * Y).trace() == (Z.H * Z * K1 * F * F.H * K1.H).trace()
assert ((Z.H * Z) ** 2).trace() == ((F * F.H) ** 2).trace() == (B.H * B).trace()
print('PASS congruence, singular complex factors and cyclic Gram identity')

s, c, x = symbols('s c x')
P = Matrix([[s, c], [c, s]])
op = operator2(lambda X: (P * ell(X) + ell(X) * P) / 2)
assert factor((x * eye(4) - op).det() - (x + s) * (x + r * s) *
              (x*x - (1 + r) * s * x + r * (s*s - c*c))) == 0
print('PASS diagonal characteristic polynomial')

f, g, u, v, h = symbols('f g u v h')
F = Matrix([f, g])
d = Matrix([u, v])
C = Matrix([[1, h], [h, 1]])
m = F + (C - eye(2)) * d
assert simplify(fro(F, F) + 2*h*u*v - fro(m, C.inv() * m) -
                fro(F - d, (eye(2) - C.inv()) * (F - d))) == 0
print('PASS one-axis completed-square identity')

