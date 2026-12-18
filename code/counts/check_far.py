"""Deterministic checks for the proof excluding overlaps away from zero.

Run with Python 3.10 or later. No third-party packages are used.
Fractions check the algebra exactly. Floating point Simpson quadratures
independently check the Gaussian boundary integral and its prefactor.
The proof does not depend on quadrature.
"""

from fractions import Fraction
from itertools import product
from math import erfc, exp, fsum, pi, sqrt


def overlaps(z):
    z = Fraction(z)
    return (1-z*z)/(1+z*z), 2*z/(1+z*z)


def algebra():
    d12, d21, d21j = Fraction(2, 11), Fraction(1, 4), Fraction(3, 13)
    count = 0
    for rho, x in product((Fraction(3, 8), Fraction(49, 50)), (Fraction(5, 3), Fraction(3, 5))):
        P = Fraction(4, 11)
        p0 = P/rho
        Q = p0-P
        D1, D2 = p0/x-P*x, p0*x-P/x
        assert D1+D2 == Q*(x+1/x)
        assert D1-D2 == -(P+p0)*(x-1/x)
        for z1, z2 in product((Fraction(1, 100), Fraction(3, 4), 1, 4, 120), repeat=2):
            a, s = overlaps(z1)
            b, t = overlaps(z2)
            assert s*s == 1-a*a and t*t == 1-b*b
            B = (Q-d12-b*Q)/t
            Cj = (Q-d21j-b*Q)/t
            D = (Q-a*(Q-d12)-b*(Q-d21)+a*b*Q)/(s*t)
            assert t*(B+rho*Cj) == (1+rho)*(1-b)*Q-d12-rho*d21j
            assert D*s*t == a*d12+b*d21+Q*(1-a)*(1-b)
            m, d = Fraction(5, 8), Fraction(7, 13)
            for raw1, raw2 in product((-1, 0, 1), repeat=2):
                U1, U2 = max(0, raw1), max(0, raw2)
                V1, V2 = max(0, -raw1), max(0, -raw2)
                f1, f2 = U1-m, U2-m
                g1, g2 = d-V1, d-V2
                F, W = (f2-a*f1)/s, (g2-b*g1)/t
                H = x*F+W-B*f1/P
                assert x*F == max(-x*((1-a)*m+a*U1)/s, H+B*f1/P-((1-b)*d+b*V1)/t)
                count += 1
    print("Exact checks passed on", count, "rational test cases.")


def phi(x):
    return exp(-x*x/2)/sqrt(2*pi)


def simpson(f, low, high, n):
    assert n % 2 == 0
    h = (high-low)/n
    return (f(low)+f(high)+fsum((2+2*(i % 2))*f(low+i*h) for i in range(1, n)))*h/3


def gaussian():
    # Condition on N1=x and integrate the positive part of B-N2 first.
    # At u=-1 split the inner domain at the additional breakpoint B=-x.
    for u in (-1.0, -0.8, -0.45, 0.0, 0.5, 0.875):
        sigma = sqrt(1-u*u)

        def at_b(b):
            def at_x(x):
                delta = b-u*x
                if sigma > 0:
                    slack = sigma*phi(delta/sigma) + 0.5*delta*erfc(-delta/(sqrt(2)*sigma))
                else:
                    slack = max(0.0, delta)
                return phi(x)*(x-b)*slack
            return simpson(at_x, abs(b) if u == -1.0 else b, 11, 1200)

        value = simpson(at_b, -10, 10, 1600 if u == -1.0 else 800)
        exact = 2*(1-u)**1.5/(3*sqrt(pi))
        print(f"u={u: .3f} integral={value:.10f} formula={exact:.10f} diff={value-exact:.3g}")
        assert abs(value-exact) < 1e-8
    assert abs(2/(3*sqrt(pi))*3*sqrt(pi)/4-0.5) < 1e-14


if __name__ == "__main__":
    algebra()
    gaussian()

