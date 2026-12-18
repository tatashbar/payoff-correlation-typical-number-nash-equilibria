#!/usr/bin/env python3
"""Exact finite algebra diagnostics. No estimates of a spectral gap."""
from fractions import Fraction as F
from random import Random
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")

rng = Random(120517)
trees = 0
for depth in (1, 2, 3, 5, 8):
    for power in (F(0), F(1, 4), F(3, 4)):
        steps = [power + (1 - power)*F(l, depth) for l in range(depth)]
        coeffs = [(steps + [F(1)])[l+1] - steps[l] for l in range(depth)]
        assert all(c == (1-power)/depth for c in coeffs)
        for _ in range(5):
            # Arbitrary conditional masses at each edge of a binary tree.
            # At leaves use a Gibbs draw with prescribed first two jets.
            def combine(l):
                w = F(rng.randint(1, 9), 10)
                def mean(x, y):
                    return w*x + (1-w)*y
                if l == depth:
                    da, db = (F(rng.randint(-7, 11)) for _ in range(2))
                    ha, hb = (F(rng.randint(-9, 0)) for _ in range(2))
                    d = mean(da, db)
                    a = mean(ha + da*da, hb + db*db)
                    return d, a - d*d, a, []
                (da, ha, aa, qa), (db, hb, ab, qb) = combine(l+1), combine(l+1)
                d = mean(da, db)
                q = mean(da*da, db*db)
                h = mean(ha, hb) + steps[l]*(q - d*d)
                return d, h, mean(aa, ab), [q] + [mean(a, b) for a, b in zip(qa, qb)]
            grad, hess, raw, means2 = combine(0)
            assert hess + power*grad**2 == raw - sum(c*v for c,v in zip(coeffs, means2))
            assert all(a <= b for a, b in zip([grad**2]+means2, means2))
            trees += 1
print("PASS finite derivative recursion and telescoping weights on", trees, "exact trees")

# Covariance identities at disjoint active sets. Work in score space,
# dividing A by t. For one cell use z=(g1*x2_b,g2*x1_a).
n, k = 8, 2
cases = 0
for m in (1, 2, 3):
    D = m*n
    for r in (F(-9,20), F(2,3), F(0)):
        for lam in (F(0), F(1,5), F(1)):
            xp = [[2 if h <= j%n < h+k else 0 for j in range(D)] for h in (0,1)]
            xt = [[2 if h <= j%n < h+k else 0 for j in range(D)] for h in (3,4)]
            y = [xp[0], [(-1 if r < 0 else 1)*b for b in xp[1]]]
            def action(x):
                z = [[F() for _ in range(D)] for _ in range(2)]
                for a in range(D):
                    for b in range(D):
                        c = (1-lam)*F(a//n == b//n,n) + lam/D
                        u, v = y[0][a]*xp[1][b], y[1][b]*xp[0][a]
                        z[0][a] += c*x[1][b]*(u+r*v)
                        z[1][b] += c*x[0][a]*(r*u+v)
                return z
            assert action(xp) == [[(1+abs(r))*b for b in t] for t in y]
            assert action(xt) == [[0]*D, [0]*D]
            cases += 1
print("PASS disjoint configuration curvature identities on", cases, "covariance choices")
