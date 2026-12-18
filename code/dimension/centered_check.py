#!/usr/bin/env python3
"""Exact cell-by-cell conditional score covariance checks after centering."""
from fractions import Fraction as F
from random import Random
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")
rng = Random(231554)
checks = 0
for n,m in ((3,2),(4,3)):
    D = n*m
    for lam in (F(0),F(1,3),F(1)):
        B = [[(1-lam)*(a==b)+lam/m for b in range(m)] for a in range(m)]
        C = [[B[a//n][b//n]/n for b in range(D)] for a in range(D)]
        for r in (F(-9,20), F(3,5)):
            # xi and eta need only have zero mean in each block.
            def draw():
                out = []
                for _ in range(m):
                    z = [rng.randint(-5,6) for _ in range(n)]
                    out.extend([a-F(sum(z),n) for a in z])
                return out
            xi, eta = draw(), draw()
            q = [sum(xi[h]*eta[h] for h in range(j*n,(j+1)*n))/n for j in range(m)]
            # Linear forms in the pair M1_ab and M2_ba for residual row i.
            def form(i,v,side):
                return [(p,q) if side==0 else (q,p) for p,q in
                        [(v[b]*(a==i), -r*C[i][b]*v[b]) if side==0
                          else (v[a]*(b==i), -r*C[i][a]*v[a])
                         for a in range(D) for b in range(D)]]
            def cov(u,v):
                return sum(C[k//D][k%D]*(x*a+y*b+r*(x*b+y*a))
                           for k,((x,y),(a,b)) in enumerate(zip(u,v)))
            rows = [[form(i,xi,side) for i in range(D)] for side in range(2)]
            cols = [[form(i,eta,side) for i in range(D)] for side in range(2)]
            for i in range(D):
                for j in range(D):
                    cond = (i==j)*sum(B[i//n][l]*q[l] for l in range(m))
                    cond -= r*r*sum(B[i//n][l]*B[l][j//n]*q[l] for l in range(m))/n
                    for side in (0,1):
                        assert cov(rows[side][i],cols[side][j]) == cond
                        assert cov(rows[side][i],cols[1-side][j]) == r*C[i][j]*xi[j]*eta[i]
                        checks += 2
print("PASS exact centered conditional covariance contractions",checks)
