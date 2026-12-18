"""Algebraic checks and separate floating point diagnostics for the negative law."""
from math import cos, exp, log, pi, sin, sqrt

import sympy as sy
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ndtr


def identities():
    rho, p, x = sy.symbols("rho p x", positive=True)
    u, v, w, y, a1, a2 = sy.symbols("u v w y a1 a2", real=True)
    eta = 1 - rho
    P = p * rho
    zeta = eta * p / sy.sqrt(P)
    psi = lambda l, m: -rho*(l+m)**2/(4*eta) + rho*(l-m)**2/(4*(1+rho))
    verify = lambda expr: sy.simplify(expr) == 0
    # Scalar centering and exponent.
    assert verify(rho*zeta/eta - sy.sqrt(P))
    assert verify(1 - (1-2*p+P) - p*sy.log(P) - rho*zeta**2/eta
                  + p*(sy.log(p)-1) + p*sy.log(rho))
    # Simultaneously complete both diagonal trace terms.
    assert verify(psi(u,v)+psi(w,y) + 2*rho*zeta**2/eta
                  - sy.sqrt(P)*(4*zeta-u-v-w-y)
                  - psi(u-zeta,v-zeta)-psi(w-zeta,y-zeta))
    # Off-diagonal tilt, exact nonnegative remainder.
    assert verify(u**2/2 - psi(u,v) - (u+rho*v)**2/(2*(1-rho**2)))
    # Diagonal reciprocal tilts, before optimizing d.
    d, c = (x-1/x)/2, (x+1/x)/2
    diagonal = -(x-1)*a1 - (1/x-1)*a2 - P*((x-1)**2+(1/x-1)**2)/2
    remove = psi((a1-p)/sy.sqrt(P), (a2-p)/sy.sqrt(P))
    loss = (P+p)*(d+(a1-a2)/(2*(P+p)))**2
    surplus = (p-P)*(c-1-(a1+a2-2*p)/(2*(p-P)))**2
    assert verify(diagonal - remove + loss - surplus)
    # Conditional upper, including the discarded nonnegative diagonal square.
    # For general reciprocal x,1/x the loss is added back; at the
    # specified d of the theorem this exact term vanishes.
    zeta1, zeta2 = (a1-P)/sy.sqrt(P), (a2-P)/sy.sqrt(P)
    before = (psi(zeta1, zeta2) + P*(x**2 + 1/x**2)/2
              + sy.sqrt(P)*(x*zeta1 + zeta2/x))
    square = (sy.sqrt(P)*(zeta1+zeta2)-2*(p-P)*c)**2/(4*(p-P))
    assert verify(before - (p-square+loss))
    # The active loss is twice the inactive gain in the variance correction.
    t, h = sy.symbols("t h", positive=True)
    assert verify(sy.integrate(h**2-t**2, (t, 0, h))-2*h**3/3)
    assert verify(sy.integrate((h-t)**2, (t, 0, h))-h**3/3)
    # Boundary slope, including the second order lower coefficient.
    eps, b, g = sy.symbols("eps b g", positive=True)
    trial = sy.Rational(1,2) - b*eps/(2*b) + g*eps**2
    assert verify(sy.series(-trial*sy.log(1-eps), eps, 0, 3).removeO()
                  - eps/2 + eps**2/4)
    # Endpoint objective quadratic before optimizing the antisymmetric mode.
    A, B, D, t, H = sy.symbols("A B D t H", real=True)
    a1, a2, d = b+t*A, b+t*B, t*D
    tau, ups = d/a1, -d/a2
    expr = ((b*(tau+ups)-b**2*(tau**2+ups**2)/2)/2
            - H*t**2*(A**2+B**2)/4
            - ((1-a1**2)*tau**2+(1-a2**2)*ups**2)/4 - d**2/4)
    want = -H*(A**2+B**2)/4 + D*(B-A)/(2*b) - D**2*(1/(2*b**2)+sy.Rational(1,4))
    assert verify(sy.diff(expr,t,2).subs(t,0)/2 - want)
    print("Exact scalar, matrix, triangular tilt, conditional upper and boundary identities passed.")


def phi(x):
    return exp(-x*x/2)/sqrt(2*pi)


def diagnostics(rho):
    eta = 1-rho
    a0 = brentq(lambda a: 1+a*a-a*phi(a)/ndtr(-a)-rho, 0., 6.)
    p = ndtr(-a0)
    P = p*rho
    # K'(t) is the equal-threshold bivariate survival probability.
    # Integrate its derivative in angle coordinates and solve
    # (K(cos(alpha))-P*cos(alpha))/(1-cos(alpha)) = 0.
    def weight(u):
        return exp(-a0**2/(1+cos(u)))/(2*pi)

    def residual(alpha):
        if alpha == 0:
            return -eta*p
        return -eta*p + quad(
            lambda u: weight(u)*(1-(sin(u/2)/sin(alpha/2))**2),
            0, alpha, epsabs=1e-14)[0]

    alpha = brentq(residual, 0., pi/2, xtol=1e-14)
    t_star = cos(alpha)
    tau = 2*sin(alpha/2)**2/t_star
    a = a0/sqrt(t_star)
    spectral = (p - quad(weight, 0, alpha, epsabs=1e-14)[0])/P

    # Independent checks by direct one-dimensional integration in z.
    def expectation(fun):
        return quad(lambda z: fun(z)*phi(z), -12, 12, epsabs=1e-11,
                    epsrel=1e-11, points=[a] if a < 12 else [0])[0]

    def conditional(z):
        return ndtr((z-a)/sqrt(tau))

    def m(z):
        return ((z-a)*conditional(z) + sqrt(tau)*phi((z-a)/sqrt(tau)))/sqrt(P)

    assert 0 < spectral < 1 and 0 < t_star < 1
    assert abs(expectation(conditional)-p) < 2e-8
    assert abs(expectation(lambda z: conditional(z)**2)/P-spectral) < 2e-8
    assert abs(expectation(lambda z: m(z)**2)-1) < 2e-8
    print(f"{-rho:7.3f} {p:12.8f} {a0:12.8f} {tau:13.6g} "
          f"{spectral:12.8f} {-p*log(rho):12.8f}")


if __name__ == "__main__":
    identities()
    print("Floating point diagnostics only, without certified error bounds.")
    print("      r            p      a_star           tau     spectral        lower")
    for r_abs in (0.999, 0.99, 0.95, 0.9, 5/6, 0.75, 0.5, 0.45, 0.25, 0.2):
        diagnostics(r_abs)
