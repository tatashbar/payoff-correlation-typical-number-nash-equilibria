"""Numerical cross-checks for the order-p sparse expansion.

Compare a direct scalar maximization of the fixed-size mean formula,
the uniform crossover expression, and the entropy of the bounded
active density. These tests are numerical illustrations, not certificates.
"""
from math import exp, log, log1p, pi, sqrt
from scipy.optimize import brentq, minimize_scalar
from scipy.special import log_ndtr, ndtr

LOG2 = log(2.)
LOG2PI = log(2.*pi)
HPLUS = (LOG2PI+1.)/2.-LOG2


def phi(x):
    return exp(-0.5*(LOG2PI+x*x))


def active(v, M=None):
    if M is None:
        lo, hi = -v, float("inf")
    else:
        lo, hi = max(-M, 1./M-v), M
    mass = ndtr(hi)-ndtr(lo)
    e1 = (phi(lo)-phi(hi))/mass
    e2 = 1.+(lo*phi(lo)-(hi*phi(hi) if M is not None else 0.))/mass
    norm2 = v*v+2*v*e1+e2
    variance_ratio = (e2-e1*e1)/norm2
    entropy = log(mass)+(LOG2PI+e2-log(norm2))/2.
    return variance_ratio, 2.*(entropy-HPLUS)


def best_tie(L, b):
    p = exp(-L)
    def stationary(t):
        return log1p(-p)-0.5*(LOG2PI+t*t)-log_ndtr(t)+L-log(b*t)
    t = brentq(stationary, 0.01, 2.*sqrt(L))
    tail_log = log(-log_ndtr(t)) if t < 9. else log_ndtr(-t)
    return -2.*(1.-p)*exp(tail_log+L)-b*t*t


def optimize(fun, L):
    res = minimize_scalar(lambda x: -fun(x), bounds=(0.,2.*sqrt(L)),
                          method="bounded", options={"xatol":1e-10})
    assert res.success
    return (0., fun(0.)) if fun(0.) > -res.fun else (res.x,-res.fun)


def trial(L, r):
    p = exp(-L)
    B, C = 1./(1.+r), r/(1.+r)
    t2 = 2.*L-log(L)-log(4.*pi*B*B)
    lam = C*t2
    def upper(v):
        q, ent = active(v)
        return best_tie(L, B+C*q)+ent
    def angle(v, M=None):
        q, ent = active(v,M)
        return ent-lam*q
    h = L-(1.-p)*log1p(-p)/p if p > 0 else L+1.
    direct = 2.*h-2.*LOG2+optimize(upper,L)[1]
    v, D = optimize(angle,L)
    fine = 2.*L+2.-2.*LOG2-B*(t2+2.)+D
    if r == 0.:
        assert abs(fine-log(L)-log(pi)) < 1e-9
    fixed = None
    if r >= 0.1:
        simple = 2.*C*L-C*log(L)+1.-2.*B+B*log(4.*pi*B*B)-log(2.*C)
        fixed = abs(fine-simple)
    return [abs(direct-fine), abs(angle(v,50.)-D), abs(angle(v,500.)-D), fixed]


def main():
    print("All errors in units of p. Maxima over each test grid.")
    print("L | direct vs fine | bounded M=50 | bounded M=500 | fixed r >= .1")
    for L in (20,100,500,2500,12500):
        grid = [0., .1/L, 1./L, 5./L, 1./sqrt(L), .1, .25, .5, .9, .999999]
        cols = zip(*(trial(L,r) for r in grid))
        row = [max(x for x in col if x is not None) for col in cols]
        print(f"{L:5d}   "+"    ".join(f"{x:11.6g}" for x in row))
    assert row[0] < .01 and row[-1] < .01
    assert row[2] < .01 and row[2] < row[1]


if __name__ == "__main__":
    main()
