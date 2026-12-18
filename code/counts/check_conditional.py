#!/usr/bin/env python3
"""Finite-size check of the row proof, with fresh matrices from a fixed seed.

This script verifies geometric identities and the conditional refresh calculation.
It does not extrapolate finite-size measurements to an asymptotic probability.
Usage: python3 check_conditional.py
Requires NumPy.
"""
from itertools import combinations
import math
import numpy as np


def positive_direction(M, support, rows):
    """Positive unit column direction yielding a common tie on selected rows."""
    u = np.linalg.solve(M[np.ix_(rows, support)], np.ones(len(support)))
    if np.all(u < 0):
        u = -u
    if np.min(u) <= 0:
        return None
    y = np.zeros(M.shape[1])
    y[list(support)] = u / np.linalg.norm(u)
    v = M @ y
    z = np.mean(v[list(rows)])
    if np.any(np.delete(v, rows) >= z):
        return None
    return y, z


def enumerate_equilibria(A, B):
    n = len(A)
    for k in range(1, n + 1):
        for I in combinations(range(n), k):
            for J in combinations(range(n), k):
                row = positive_direction(A, J, I)
                col = positive_direction(B.T, I, J)
                if row is not None and col is not None:
                    yield I, J, *row, *col


def check_withheld(A, B, I, J, y, z, r, rng):
    """For active and inactive rows construct an explicit successful refresh."""
    n = len(A)
    h = n ** -0.25
    t = math.sqrt(1 - h*h)
    sigma = math.sqrt(1 - r*r)
    counts = np.zeros(2, dtype=int)
    for i in range(n):
        if len(I) == 1 and i in I:
            continue  # The active representation requires another active row.
        I0 = [j for j in I if j != i]
        G = (A[i] - r*B[i]) / sigma
        b_y = (z - r*B[i].dot(y)) / sigma
        raw = math.sqrt(2) * (b_y - t*G.dot(y)) / h
        active = i in I
        d = raw if active else min(0., raw)
        assert abs(d) <= math.sqrt(2)*h*abs(b_y) + 1e-9
        Z = rng.standard_normal(n)
        offset = rng.uniform(-2., 2.)
        Z += (d + offset - Z.dot(y))*y
        W = rng.standard_normal(n)
        if not active:
            W += (-offset - 1.5 - W.dot(y))*y
        else:
            # Basis for the two-dimensional exposed frame.
            C = A[np.ix_(I0, J)]
            _, _, VT = np.linalg.svd(C[1:] - C[:1], full_matrices=True)
            V = np.zeros((n, 2))
            V[list(J)] = VT[-2:].T
            e = V.T @ y
            ep = np.array([-e[1], e[0]])
            b = V.T @ (A[I0[0]] - r*B[i]) / sigma
            assert np.linalg.norm(y - V @ e) < 1e-8
            assert abs(b @ e - b_y) < 1e-8
            s = (V.T @ G - b) @ ep
            assert np.linalg.norm(V.T @ G - b - s*ep) < 1e-8
            # Broadening by a shift of size eta in the observed direction.
            eta = n**-2
            v = rng.uniform(-eta, eta)
            H = G + v*y
            assert np.linalg.norm(V.T @ H - b - s*ep - v*e) < 1e-8
            # Rebuild the exact active pin with a bounded planar test.
            bp = math.sqrt(2)*(b - t*(V.T @ G))/h - V.T @ Z
            m = -bp @ ep
            sp = m + (1 if m >= 0 else -1)*1.5
            test = bp + sp*ep
            assert abs(sp) >= 1 and np.linalg.norm(test) <= abs(offset) + 2
            jac = abs(np.linalg.det(np.column_stack([-sp*e, ep])))
            assert abs(jac/abs(sp) - 1.) < 1e-8
            W += V @ (test - V.T @ W)
        Anew = A.copy()
        Anew[i] = r*B[i] + sigma*(t*G + h*(Z+W)/math.sqrt(2))
        check = positive_direction(Anew, J, I)
        assert check is not None
        assert np.linalg.norm(y-check[0]) < 1e-7
        assert abs(z-check[1]) < 1e-7
        counts[int(active)] += 1
    return counts


def slab_measure(L, U, mark, G, eta):
    """Quadrature for an arbitrary finite mesh of weighted directions."""
    return np.sum(mark * (np.abs(L @ G - U) <= eta))


def stress_common_denominator(rng):
    """Each old shifted wide slab must dominate the same narrow denominator."""
    for _ in range(250):
        n = int(rng.integers(3, 16))
        L = rng.standard_normal((128, n))
        L /= np.linalg.norm(L, axis=1)[:, None]
        H = rng.standard_normal(n)
        eta = n**-2
        U = L @ H + eta*rng.uniform(-3., 3., len(L))
        mark = rng.uniform(size=len(L))
        narrow = slab_measure(L, U, mark, H, eta)
        for y in L[:12]:
            G = H - rng.uniform(-eta, eta)*y
            assert slab_measure(L, U, mark, G, 2*eta) >= narrow
            assert abs((H-G) @ (H+G)) <= 2*eta*np.linalg.norm(H) + eta**2 + 1e-11
    for m in (0., 1e-9, -1e-9, 1., -1., 1e3, -1e3, 1e9, -1e9):
        e = np.array([.6, .8])
        ep = np.array([-.8, .6])
        vertex = 2.*e - m*ep
        s = m + (1 if m >= 0 else -1)*1.5
        assert abs(s) >= 1.
        assert np.linalg.norm(vertex + s*ep - (2.*e + np.sign(s)*1.5*ep)) < 1.e-6


def main():
    rng = np.random.default_rng(7041301)
    stress_common_denominator(rng)
    print("3000 common-denominator comparisons and 9 vertex tests passed")
    n = 4
    for r in (-.999, -.45, 0., .45, .999):
        total = 0
        counts = np.zeros(2, dtype=int)
        for _ in range(32):
            A, E = rng.standard_normal((2, n, n))
            B = r*A + math.sqrt(1-r*r)*E
            equilibria = list(enumerate_equilibria(A, B))
            assert len(equilibria) >= 1
            total += len(equilibria)
            weights = rng.uniform(size=len(equilibria))
            D = np.zeros((2, n))
            for w, (I, J, y, z, x, u) in zip(weights, equilibria):
                D[0] += w*(B @ y)**2
                D[1] += w*(A.T @ x)**2
                counts += check_withheld(A, B, I, J, y, z, r, rng)
                counts += check_withheld(B.T, A.T, J, I, x, u, r, rng)
            cap = np.linalg.norm(B, 2)**2 + np.linalg.norm(A, 2)**2
            assert D.sum() / weights.sum() <= cap + 1.e-10
        assert min(counts) > 0
        print(f"r={r: .3f} games=32 equilibria={total} inactive={counts[0]} active={counts[1]}")
    print("All energy and exact conditional row tests passed.")


if __name__ == "__main__":
    main()
