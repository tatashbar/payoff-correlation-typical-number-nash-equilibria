#!/usr/bin/env python3
"""Exact arithmetic checks for the Gaussian projection upper bound.

No random games, Monte Carlo, packages or network calls. These are finite
regression tests, not replacements for the entropy or compactness proofs.
The cases include negative and positive correlation, the degenerate
identical-payoff case, asymmetric updates, and skipping either axis.
"""

from fractions import Fraction as F
from itertools import product


def likelihood(r, x, y):
    if r == 1:
        assert x == y
        return x * x / 2
    return (r*x*y - r*r*(x*x+y*y)/2) / (1-r*r)


def norm(r, x, y):
    return x*x+y*y-2*likelihood(r, x, y)


def circle(t):
    """A signed rational alpha with R>0 and alpha^2+R^2=1."""
    return 2*t/(1+t*t), (1-t*t)/(1+t*t)


def rotated(D, u, v):
    def frame(u):
        a, b = u
        return ((a, b), (-b, a))
    return [[sum(x[i]*D[i][j]*y[j] for i in range(2) for j in range(2))
             for y in frame(v)] for x in frame(u)]


def step(r, params, skip):
    # skip is an index of an omitted axis, or 2 for a full update.
    t0, t1, h0, h1 = params
    c = [circle(t0), circle(t1)]
    g = [h0+2*t1, h1-3*t0]
    d = [t0-h1, t1+h0]
    zp = [h1+2*h0, t0-t1]
    if r == 1:
        g, zp[1] = list(d), zp[0]
    if skip < 2:
        c[skip] = circle(F(0))
        g[1-skip] = d[1-skip] = F(0)
    a, R = list(zip(*c))
    b = [d[1-i]*R[1-i] for i in range(2)]
    w = [R[1-i]*zp[i]+a[1-i]*g[i] for i in range(2)]
    z = [a[i]*b[i]+R[i]*w[i] for i in range(2)]
    # Lower bound left after log scales and score squares cancel.
    diff = 2*(likelihood(r, *z)-likelihood(r, *zp))
    for i in range(2):
        j = 1-i
        diff += -b[i]**2+(g[i]-a[j]*w[i])**2/R[j]**2
        if r != 1:
            diff += (d[i]-r*g[i])**2/(1-r*r)
    D = [((F(0), d[1-i]), (g[i], zp[i])) for i in range(2)]
    A, B = [rotated(D[i], c[i], c[1-i]) for i in range(2)]
    assert [A[0][0], B[0][0]] == z
    # Once rotated, only a matched pair and two conditional squares remain.
    full = norm(r, A[1][1], B[1][1])
    for x, y in [(A[1][0], B[0][1]), (B[1][0], A[0][1])]:
        if r == 1:
            assert x == y
        else:
            full += (y-r*x)**2/(1-r*r)
    assert diff == full and diff >= 0
    return diff == 0


def posterior(s, p, q, h):
    # Verify completion of squares in the hidden-field information bound.
    t, z, B = (p, q), (q-h, h+2*p), h-3*q
    tau2 = s*s+p*p+q*q
    delta = [u-v*B/tau2 for u, v in zip(z, t)]
    dot = lambda a, b: sum(x*y for x, y in zip(a, b))
    lhs = B*B/tau2 + dot(delta, delta)+dot(delta, t)**2/(s*s)
    rhs = dot(z, z)+(B-dot(z, t))**2/(s*s)
    assert lhs == rhs


if __name__ == "__main__":
    corr = [F(-999,1000), F(-9,20), F(-1,4), F(0), F(2,5), F(999,1000), F(1)]
    ts = [F(-4,5), F(0), F(2,3)]
    vals = [F(-5,3), F(0), F(4,7)]
    for r in corr:
        total = zeros = 0
        for val in product(ts, ts, vals, vals):
            for skip in (0, 1, 2):
                zeros += step(r, val, skip)
                total += 1
        print(f"correlation {r}, exact rotated identities {total}, equality cases {zeros}")
    count = 0
    for args in product([F(1,100), F(1,3), F(2)], vals, vals, vals):
        posterior(*args)
        count += 1
    print(f"exact posterior square completions {count}")
    print("PASS")
