#!/usr/bin/env python3
"""Independent diagnostics for the small-overlap proof.

The exact check uses rational arithmetic.  The other checks use elementary
Gaussian quadrature and are diagnostics only.  The finite-epsilon stress
test deliberately uses a surrogate ray family with the right leading field
scale, not a numerical solution of the stationary equations.  It integrates
on |B|,|R_*^1| <= 11 and uses exact Gaussian tails for the second copy.
"""
from fractions import Fraction as F
import math
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad_vec
from scipy.special import ndtr


def phi(x):
    return np.exp(-x*x/2)/math.sqrt(2*math.pi)


def layer(B):
    p, r = ndtr(-B), ndtr(B)
    q = (phi(B) - B*p)*(phi(B) + B*r)
    return 3*math.sqrt(math.pi)/4*np.array(
        [p*r, q, (p-q)*r, q*r, q*p, (r-q)*p])


def leading_checks():
    # In units of 1/sqrt(pi), int p*r = 1 and int q = 2/3.
    # The multiplier from the density of B divided by epsilon is 3/4.
    q = F(3, 4)*F(2, 3)
    c1, c2 = F(3, 4)-q/2, q/2
    d1, d2 = 2*c1, 2*c2-2*q
    assert (d1, d2) == (1, F(-1, 2))
    assert d1*d1-d2*d2 == F(3, 4)
    print('EXACT residual diagonal, off-diagonal, determinant:',
          d1, d2, d1*d1-d2*d2)
    x, error = quad_vec(layer, -np.inf, np.inf, epsabs=1e-13, epsrel=1e-13)
    assert np.max(abs(x-np.array([.75, .5, .5, .25, .25, .5]))) < 1e-12
    print('NUMERIC layer moments:', *map(lambda a: f'{a:.12g}', x))
    print('quadrature error estimate:', f'{error:.3g}')


def moments(B, beta=0., delta=0.):
    # Integrals on u>0 of u^j phi(B+u) exp(beta*u - delta*u^2/2)
    size = 1 + delta
    arg = (beta-B)/np.sqrt(size)
    m0 = np.exp((arg*arg-B*B)/2)*ndtr(arg)/np.sqrt(size)
    m1 = ((beta-B)*m0 + phi(B))/size
    m2 = ((beta-B)*m1 + m0)/size
    return m0, m1, m2


def stress(eps, scale, signed, order=64):
    # Have both signs, asymmetric correlations, a reciprocal scale tilt,
    # a linear correction, a jump at the threshold and a moving center.
    pi, sqrt = math.pi, math.sqrt
    x, w = leggauss(order)
    B = 11*x[:, None, None]
    Z, wz = hermegauss(10)
    Z = Z[None, :, None]
    u = 4/(3*sqrt(2)*pi)
    v = 2/(3*sqrt(pi))
    wbz = (11*w[:, None, None]*wz[None, :, None]/sqrt(2*pi)
           * phi((B-v)*eps/u)*eps/u)
    k = (1-eps)/sqrt(2)
    beta = (eps*sqrt(3)/4*Z + eps**3*(v-B))/k
    delta = signed*9*pi*pi/16*eps**3/(k*k)
    weight = math.exp(.5*eps)
    ap, am, av = [weight*y for y in moments(B, beta, delta)]
    ip, im, iv = moments(-B)
    norm = ap+ip
    m, d = am/norm, im/norm
    psi = B+m-d
    vf, vg, q = av/norm-m*m, iv/norm-d*d, m*d
    coefficients = np.array([np.sum(wbz*z)/eps for z in
                             (vf*(vg+q), q*(vg+q), q*(vf+q), vg*(vf+q))])
    a, b = scale, -.6*scale
    xp, xn = math.exp(.3*scale*scale)/sqrt(1-a*a), 1/sqrt(1-b*b)
    result = 0.
    for lo, hi in [(-11, B), (B, 11)]:
        r = (lo+hi)/2+(hi-lo)*x/2
        wr = (hi-lo)*w/2*phi(r)
        U, V = np.maximum(r-B, 0.), np.maximum(B-r, 0.)
        f1, g1 = U-m, d-V
        wr = wr*np.where(r>B, weight*np.exp(beta*U-delta*U*U/2), 1.)/norm
        shift = (a*xp+.2*eps*scale)*f1+b*xn*g1
        D = -xp*m+xn*d-shift
        # Integrate exp(R_i) under the second, actual marginal using
        # the two affine formulas for H_i. Subtract one before averaging.
        M = weight*moments(D, (beta-psi)/xp, delta/xp**2)[0]
        M += moments(-D, psi/xn, 0.)[0]
        diff = np.exp(-B*psi+psi*psi/2)*M/norm-1
        result += np.sum(wbz*wr*diff)
    return coefficients, result/(eps*scale)**2


if __name__ == '__main__':
    leading_checks()
    print('NUMERIC truncated stress test, surrogate field family')
    print('sign  eps     a       coeffs for direct/reversed tests       '
          'E_0(exp(R)-1)/(eps*a)^2')
    for sign in (-1, 1):
        for e in (.04, .02, .01, .005):
            for a in (.08, -.02, .002):
                coeff, ratio = stress(e, a, sign)
                print(f'{sign:+d}   {e:.3f}  {a:+.3f}   ',
                      ' '.join(f'{v:.7f}' for v in coeff),
                      f'    {ratio:+.7f}')
                assert np.max(abs(coeff-[.5, .25, .25, .5])) < 3*e
                assert abs(ratio) < 2
    print('All diagnostics passed.')
