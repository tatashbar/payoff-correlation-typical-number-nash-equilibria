"""Finite rational algebra checks for correlated projection transfer.

Run python3 -I -B transfer_checks.py. These are checks of signs and
normalizations at selected inputs, not an asymptotic proof.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict


def matrix(m, n):
    return [[F(0) for j in range(n)] for i in range(m)]


def dot(u, v):
    assert len(u) == len(v)
    return sum(a*b for a, b in zip(u, v))


def mv(M, v):
    return [dot(row, v) for row in M]


def diff(u, v):
    return [a-b for a, b in zip(u, v)]


def solve(M, x):
    aug = [row[:] + [value] for row, value in zip(M, x)]
    for i in range(len(aug)):
        assert aug[i][i] > 0  # SPD at the test inputs
        aug[i] = [a/aug[i][i] for a in aug[i]]
        for j in range(len(aug)):
            if i != j:
                aug[j] = diff(aug[j], [aug[j][i]*a for a in aug[i]])
    return [row[-1] for row in aug]


def reorder(keys):
    assert len(set(keys)) == len(keys)
    parity = sum(a>b for i,a in enumerate(keys) for b in keys[i+1:]) % 2
    return tuple(sorted(keys)), (-1)**parity


def check_signs(t, kappa, r, G):
    # Start directly from bar_1z X theta_2w + kappa bar_2w X theta_1z
    # and bar_2z Y theta_1w + kappa bar_1w Y theta_2z on a single cell.
    # A variable index is (side, channel, copy, bar/bare).
    raw = []
    for a in range(2):
        for i in range(2):
            raw.extend([(i, t, ((i,0,a,0),(1-i,1,a,1))),
                        (i, t*kappa, ((1-i,1,a,0),(i,0,a,1)))])
    actual = defaultdict(F)
    for (i, c, keys), (j, d, others) in product(raw, repeat=2):
        if keys == others:
            continue
        key, sign = reorder(keys+others)
        actual[key] += sign*c*d*(1 if i == j else r)/2
    assert len(actual) == 28
    for p, q, a in product(range(2), repeat=3):
        keys = ((0,p,a,0),(0,1-q,a,1),(1,q,a,0),(1,1-p,a,1))
        key, sign = reorder(keys)
        assert actual[key] == -sign*G[p][q]
    assert sum(len({k[2] for k in key}) == 1 and key[0][3] != key[1][3] for key in actual) == 8
    # All mixed-covariance terms have distinct channel-cross entries
    # on either site, as required in the Frobenius norm estimate.
    for side in range(2):
        mixed = [tuple(k for k in key if k[0] == side) for key in actual
                 if key[0][1] != key[1][1]]
        assert len(mixed) == len(set(mixed)) == 16


def check(r, kappa, t, eps):
    n, ell = 4, F(3,5)
    O = [[[2,0,0,0],[F(6,5),F(8,5),0,0]],
         [[0,0,0,-2],[0,0,F(8,5),-F(6,5)]]]
    H = [[[F(1,3),F(3,11)],[F(-2,7),F(2,3)]],
         [[F(2,9),F(3,8)],[F(1,2),F(-1,5)]]]
    G = [[t*t*r,t*t*kappa],[t*t*kappa,t*t*r*kappa*kappa]]
    T = [[1,r*kappa*ell],[r*kappa*ell,1]]
    check_signs(t,kappa,r,G)
    indices = list(product(range(2),range(2),range(n)))
    m = len(indices)
    # Build the covariance by multiplying the design matrix of the
    # paired cell noises, then adding the external noises.
    records = []
    for i,p,k in indices:
        row = {}
        for h in range(n):
            cell = (k,h) if i == 0 else (h,k)
            edge = i if p == 0 else 1-i
            row[cell] = edge, t*(1 if p == 0 else kappa)*O[1-i][1-p][h]
        records.append(row)
    S, C, Delta = (matrix(m,m) for _ in range(3))
    for a, (i,p,k) in enumerate(indices):
        for b, (j,q,h) in enumerate(indices):
            S[a][b] = F(T[p][q]) if (i,k)==(j,h) else F(0)
            value = (1-t*t)*S[a][b]
            if i==j and p==q==1:
                if k==h:
                    value += t*t*(1-kappa*kappa)
                Delta[a][b] = eps*t*t*O[i][1][k]*O[i][1][h]/n
            for cell in records[a].keys() & records[b].keys():
                u, c = records[a][cell]
                v, d = records[b][cell]
                value += c*d*(1 if u==v else r)/n
            pred = S[a][b]
            if i!=j:
                pred += G[p][q]*O[i][1-q][k]*O[j][1-p][h]/n
            assert value == pred
            C[a][b] = value+Delta[a][b]
    beta = [sum(O[i][d][k]*(H[i][d][p]-ell*H[i][1-d][p])/(1-ell**2)
                for d in range(2)) for i,p,k in indices]
    shift = [sum(G[p][q]*H[1-i][1-p][q]*O[i][1-q][k] for q in range(2))
             for i,p,k in indices]
    delta = mv(Delta,beta)
    total = diff(mv(C,beta), mv(S,beta))
    assert diff(total,delta) == shift
    exp_const = n*sum(G[p][q]*H[0][1-q][p]*H[1][1-p][q]
                      for p,q in product(range(2),repeat=2))
    assert dot(beta,shift) == 2*exp_const
    assert dot(beta,delta) == n*eps*t*t*sum(h[1][1]**2 for h in H)
    field = [F((13*a % 31)-14, 10) for a in range(m)]
    obs = [x+y for x,y in zip(field,total)]
    lhs = dot(field,solve(S,field))-dot(obs,solve(C,obs))
    lhs += 2*exp_const + dot(beta,delta)
    h = diff(field,mv(S,beta))
    rhs = dot(h,solve(S,h))-dot(h,solve(C,h))
    assert lhs == rhs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    count = 0
    for r, (kappa, eps), t in product(
            [F(-2,5), F(0), F(1,7)],
            [(F(3,4), F(0)),(F(1),F(1,23)),(F(7,8),F(1,23))],
            [F(0),F(2,3),F(1)]):
        check(r,kappa,t,eps)
        count += 1
    print("PASS:", count, "exact rational cases, n=4, output overlap=3/5")
    print("Wick monomial slots 28; same-copy forward-reverse signs 8; distinct mixed channel pairs 16")
    print("Joint covariance, Onsager shift, scalar tilt and density exponent agree")
    print("Tests include kappa=t=1 with axial jitter; no uniform bound tested")
