#!/usr/bin/env python3
"""Exact finite checks for the block comparison. No numerical quadrature."""
from fractions import Fraction as F
from random import Random
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")

def site_contraction(n, m, r, x, w):
    """Negative covariance derivative, with the external t^2/2 suppressed."""
    total = F()
    for a in range(n*m):
        for b in range(n*m):
            d = (a//n == b//n) - F(1, m)
            def contract(p, q):
                a1, a2 = w[p][0][a]*x[p][1][b], w[p][1][b]*x[p][0][a]
                b1, b2 = w[q][0][a]*x[q][1][b], w[q][1][b]*x[q][0][a]
                return a1*b1 + a2*b2 + r*(a1*b2 + a2*b1)
            total += d*(contract(0,1)-contract(0,0))
    return total/(n*n*m)

def block_contraction(n, m, r, x, w):
    def overlaps(u, v, i):
        return [F(sum(u[i][a]*v[i][a] for a in range(j*n, (j+1)*n)),n)
                for j in range(m)]
    def cov(u, v):
        return sum(a*b for a,b in zip(u,v))/m - sum(u)*sum(v)/(m*m)
    X = [overlaps(x[0], x[1], i) for i in range(2)]
    S = [overlaps(w[0], w[1], i) for i in range(2)]
    def U(i,p,q):
        return overlaps(w[p], x[q], i)
    # Both cross terms are kept separately before sample exchangeability.
    return (cov(S[0], X[1]) + cov(X[0], S[1]) + r*(
        cov(U(0,0,1), U(1,1,0)) + cov(U(0,1,0), U(1,0,1))
        - 2*cov(U(0,0,0), U(1,0,0))))

rng = Random(16122026)
cases = 0
for m in (1,2,3,7):
    for n in (1,4,9):
        for r in (F(-9,20), F(-19,20), F(0), F(5,7)):
            for _ in range(3):
                def vector():
                    v=[]
                    for j in range(m):
                        u = [1]*n if rng.randrange(2) else [int(n**0.5)] + [0]*(n-1)
                        rng.shuffle(u)
                        assert sum(a*a for a in u)==n
                        v.extend(u)
                    return v
                x = [[vector() for i in range(2)] for p in range(2)]
                w = [[[rng.randint(-8,7) for a in range(n*m)] for i in range(2)] for p in range(2)]
                assert site_contraction(n,m,r,x,w)==block_contraction(n,m,r,x,w)
                cases += 1
print('PASS exact site-to-block contraction, cases', cases)

# Rational bounds for the pointwise sign obstruction.
Q = F(1,10000)
assert 2**512 > 1/Q  # e^512 exceeds 2^512
D = F(31**2-1,4)
x2 = F(1,2)-2*Q
assert D == 240 and x2>F(49,100)
mixed = 33 + 1024*Q
assert mixed < 34 and D*x2>117
print('PASS conditional sign obstruction, absolute lower bound on 4s^2 times bracket', D*x2-mixed)
