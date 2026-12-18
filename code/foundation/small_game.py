"""Numerical identity check, no Monte Carlo. Angular coarea vs orthant formula."""
from math import asin, sqrt, pi, exp, log
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre, ndtr

def orthant(r):
    # The four normalized best-response differences, one orientation.
    def derivative(t):
        z=t/2
        return (.25+asin(z/(1-2*z*z))/(2*pi))/(pi*sqrt(1-z*z))
    return 1/16+quad(derivative,0,r,epsabs=1.e-14,epsrel=1.e-13)[0]

def interior(r,N=96):
    # For x=(cos x,sin x), y=(cos y,sin y), e=(1,-1)/sqrt(2).
    # Constraints e'Ay=0, x'Be=0. Derivatives e'Ay', x'Be.
    u,w=roots_legendre(N)
    angles=(u+1)*pi/4
    v=(np.cos(angles)-np.sin(angles))/sqrt(2.)
    h=-(np.sin(angles)+np.cos(angles))/sqrt(2.)
    z=r*np.outer(v,v)
    a=r*np.outer(v,h)  # Cov(first derivative, second constraint)
    b=r*np.outer(h,v)
    det=1-z*z
    variances=(1-a*a/det)*(1-b*b/det)
    cov=r*np.outer(h,h)+a*b*z/det
    std=np.sqrt(variances)
    corr=np.clip(cov/std,-1,1)
    magn=std*(2/pi)*(np.sqrt(1-corr*corr)+corr*np.arcsin(corr))
    return np.sum(np.outer(w,w)*magn/(2*pi*np.sqrt(det)))*(pi/4)**2

def main():
    print('Numerical n=2 total expectation and identity errors')
    print('r    total(orthant)   two-constraint    difference')
    for r in [-1,-.99,-.9,-.5,-.05,0,.05,.5,.9,.99,1]:
        total=1+4*orthant(r)
        pure=1+2*asin(r/2)/pi
        both=pure+interior(r)
        print(f'{r:5.2f} {total:.12f}  {both:.12f}   {both-total:+.2e}')
        assert abs(both-total)<1.e-10
    b=sqrt(2/pi)
    V=ndtr(b)+.5*exp(-b*b/2)
    p=.5*exp(-b*b/2)/V
    print('Mean exponent, pooled fraction, slopes at zero')
    print('%.11f %.11f %.11f %.11f'%(2*log(V),p,p*b**4,-p*b**4*(1+p-b*b)/2))
    print('Exterior upper bound at negative obstruction',
          2*log(V)-.26*log(5*.63**2*pi/2))
    print('PASS')
if __name__=='__main__': main()

