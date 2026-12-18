"""Symbolic checks of the two-copy projected covariance near identical games.

The two inputs have signed overlaps u and v. Project both standardized
scores onto both standardized input directions of the opposite matrix.
Then rotate exactly to sum and difference coordinates.
"""
import sympy as s


def verify(sign):
    r, t, u, v = s.symbols("r t u v")
    gram = (s.Matrix([[1,u],[u,1]]), s.Matrix([[1,v],[v,1]]))
    noise = s.Matrix([[1,sign*t],[sign*t,1]])
    # index (side, copy, projecting direction)
    indices = [(i,a,b) for i in range(2) for a in range(2) for b in range(2)]
    def cov(x, y):
        i,a,b = x
        j,c,d = y
        if i == j:
            return noise[a,c]*gram[1-i][a,c]*gram[i][b,d]
        return r*noise[a,c]*gram[i][b,c]*gram[j][a,d]
    K = s.Matrix([[cov(x,y) for y in indices] for x in indices])
    Q = s.zeros(8)
    for a in range(2):
        for e in range(2):
            Q[a+2*e,indices.index((0,a,a))] = 1
            Q[a+2*e,indices.index((1,a,a))] = (-1)**e
            Q[a+2*e+4,indices.index((0,a,1-a))] = 1
            Q[a+2*e+4,indices.index((1,1-a,a))] = sign*(-1)**e
    assert Q*Q.T == 2*s.eye(8)
    L = (Q*K*Q.T/2).applyfunc(s.expand)
    diag = s.diag(*[q for q in (1+r,1-r,1+r*t,1-r*t) for _ in range(2)])
    assert L.subs({u:0,v:0}) == diag
    assert s.diag(*L.diagonal()) == diag
    for i in range(8):
        for j in range(8):
            f = (L-diag)[i,j]
            # Entries involving self minus vanish at every t for r=1.
            if (i in (2,3)) or (j in (2,3)):
                assert f.subs(r,1) == 0
            # Entries involving cross minus vanish at the common endpoint.
            if (i in (6,7)) or (j in (6,7)):
                assert f.subs({r:1,t:1}) == 0
            parity = 1 if (i<4) == (j<4) else -1
            assert f.subs({u:-u,v:-v}) == parity*f
    print(f"sign {sign:+d}: projected-mode diagonals, parity, and cancellations verified")


if __name__ == "__main__":
    verify(1)
    verify(-1)
