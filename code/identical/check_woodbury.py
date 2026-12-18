"""Exact rational diagnostic for the finite-dimensional perturbation identities.
Run with Python and SymPy. No random data, files or network required.
This checks the formulas in selected examples, not the probabilistic estimates.
"""
import sympy as sp
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")

Q = sp.Rational
k = 8
one = sp.ones(k, 1)
eye = sp.eye(k)
P = eye - one * one.T / k
Had = sp.Matrix([[1]])
for _ in range(3):
    Had = sp.kronecker_product(Had, sp.Matrix([[1, 1], [1, -1]]))
# These columns have squared length k. Keep all calculations rational.
basis = Had[:, 1:]
s = Q(1, 10**12)
tiny = Q(1, 10**30)
v = Q(3, 7)


def centered_simplex(i):
    vector = sp.Matrix([tiny if j == i else j + 2 for j in range(k)])
    return vector / sum(vector)


def at_support(p, q, C):
    return (eye - one*p.T)*C*(eye - q*one.T) + v*one*one.T


def check(m, row_missing):
    X = (row_missing + 1) % k
    Y = (row_missing + 4) % k
    p, q = centered_simplex(X), centered_simplex(Y)
    E = eye[:, [j for j in range(k) if j != row_missing]]
    sig = [Q(1, 10**(20+j)) if j < m else Q(j+1, 7) for j in range(k-1)]
    C = basis * sp.diag(*sig) * basis.T / k
    G = at_support(p, q, C)
    assert p.T * G == v * one.T and G * q == v * one
    U = V = basis[:, :m]  # squared norm k, scaling absorbed below
    Sigma = sp.diag(*sig[:m])
    Ds = basis[:, m:] * sp.diag(*[1/r for r in sig[m:]]) * basis[:, m:].T / k
    Ur, pr = E.T*U, E.T*p
    f0, g0 = P[:, X] / 10**4, P[:, Y] / 10**4
    h0, w0 = U.T*f0 / k, V.T*g0 / k

    # Solve the deterministic center equations from the three test stages.
    L = sp.Matrix.hstack(p, U, Ds.T[:, Y])
    LR = E.T*L
    z0 = LR * (LR.T*LR).inv() * L.T * (-C*g0)
    assert Ur.T*z0 == -k*Sigma*w0
    A = sp.Matrix.hstack(Ur, pr)
    W0 = A * (A.T*A).inv() * sp.Matrix.vstack(k*sp.eye(m), sp.zeros(1, m))
    H0 = -pr * f0.T*C*(P-V*V.T/k) / pr.dot(pr)
    B = sp.eye(E.cols) + s*H0*Ds*E
    b = B.inv().T*(pr+s*Ur*h0)
    W = W0 - b*(W0.T*b + k*Sigma*h0).T / b.dot(b)
    Hc = H0 + W*V.T/k
    H = Hc + (B*z0 - s*W*w0 - Hc*q)*one.T
    assert H*V == W and sp.eye(E.cols) + s*H*Ds*E == B

    # Solve the compressed equations exactly, without knowing the new label.
    M = Sigma + s*Ur.T*B.inv()*W/k
    h = -M.inv().T * W.T * B.inv().T * pr / k
    w = -M.inv() * Ur.T * B.inv() * H*q / k
    z = B.inv() * (H*q + s*W*w)
    u = B.inv().T * (pr + s*Ur*h)
    f, g = -Ds.T*H.T*u + U*h, -Ds*E*z + V*w
    assert h == h0 and w == w0 and z == z0
    assert g[Y] == g0[Y] > 0
    assert abs(f[X] - f0[X]) < Q(1, 10**8) and f[X] > 0

    # Compare with direct, independent solves and the reverse row-mean slope.
    G2 = G + s*E*H
    q2 = G2.inv()*one
    p2 = G2.inv().T*one
    assert p2/sum(p2) == p+s*f and q2/sum(q2) == q+s*g
    assert min(p+s*f) > 0 and min(q+s*g) > 0
    assert P*G2*(q+s*g) == sp.zeros(k, 1)
    assert P*G2.T*(p+s*f) == sp.zeros(k, 1)
    Dfull = Ds + V*Sigma.inv()*U.T/k
    i = max(range(E.cols), key=lambda j: abs((Dfull*E)[Y, j]))
    L1 = G + tiny*E[:, i]*one.T
    q1 = L1.inv()*one
    assert q1/sum(q1) == q - tiny*Dfull*E[:, i]


if __name__ == "__main__":
    for rank in range(5):
        for missing in range(k):
            check(rank, missing)
    print("PASS 40 exact rational cases, weak ranks 0 through 4, k = 8")
    print("PASS compressed equations, positive strategies, direct solves, reverse slope")

