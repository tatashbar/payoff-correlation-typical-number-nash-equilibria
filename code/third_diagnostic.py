"""Numerical cross-checks for the cubic upper estimate, not an interval proof."""
from math import exp, sqrt, pi, cos, sin, tan, log1p
from scipy.special import ndtr
from scipy.optimize import brentq
from scipy.integrate import quad

def phi(x): return exp(-x*x/2)/sqrt(2*pi)

def integrate(f,l,h): return quad(f,l,h,epsabs=1e-14,epsrel=1e-11,limit=170)[0]

def parameters(e):
    ast=brentq(lambda x:x*phi(x)/ndtr(-x)-x*x-e,0.,1.)
    p=ndtr(-ast)
    def solve(a):
        def integrand(b):
            return (1-(sin(a*b/2)/sin(a/2))**2)*exp(-ast**2/(1+cos(a*b)))
        return a/(2*pi)*integrate(integrand,0.,1.)-e*p
    th=brentq(solve,1.e-10,1.5)
    tau=1/cos(th)-1
    return ast*sqrt(1+tau),tau,p

def test(e):
    a,tau,p=parameters(e)
    t0=sqrt(tau)
    P=p*(1-e)
    # Exact conditional second moment of the competing positive part.
    # Rewrite large positive inputs via (x+tG)_+ = x+tG + (-x-tG)_+.
    def integrand(x,t):
        u=abs(x)/t
        ray=t*phi(u)-abs(x)*ndtr(-u)
        other=t0*phi(x/t0)-abs(x)*ndtr(-abs(x)/t0)
        moment=(x*x+t*t)*ndtr(-u)-abs(x)*t*phi(u)
        return phi(x+a)*(moment-2*ray*other+other*other-2*t*t*ndtr(-u)*(x>0))
    for scale in [.5,1,1.5]:
        t=t0*scale
        # Split at the kink. The Gaussian tail beyond 30 scaled widths
        # is negligible in this floating-point diagnostic.
        f=lambda x:integrand(x,t)
        g=30*max(t0,t)
        direct=integrate(f,-g,0)+integrate(f,0,g)+t*t*(ndtr(-a)-P)
        def derivative(v):
            y=sqrt(v)
            def inner(w):
                x=y*w
                return phi(w)*phi(a+x)*(x*ndtr(x/t0)+t0*phi(x/t0))
            return ndtr(-a/sqrt(1+v))-P-integrate(inner,-12,12)
        heat=integrate(derivative,tau,t*t)
        assert abs(heat-direct)<1.e-10*e**2
        if scale!=1: assert heat*(scale-1)<0
    variance=t0*integrate(lambda x:phi(a+t0*x)*ndtr(x)*ndtr(-x),-12,12)
    cubic=(-p*log1p(-e)-e/2+e*e/4)/e**3+3/16
    print('eta=%.4g    scale/eta=%.7f    variance/eta=%.7f   cubic=%.7f'%(e,t0/e,variance/e,cubic))
    return t0/e,variance/e,cubic

for e in [.05,.02,.01,.005,.001,.0005]:
    trial=test(e)
goal=(3*pi/(2*sqrt(2)),.75,29/48-pi/4)
assert max(abs(a-b) for a,b in zip(trial,goal))<.005
print('PASS 18 direct-vs-heat comparisons and limiting coefficient diagnostics')
