"""Numerical check of the six scaled equations. No interval claims.
Positive normal tail calculations are split at the transition layer.
Dependencies: numpy, scipy. No data, random initialization or network.
"""
import math
import numpy as np
from scipy.optimize import root, brentq
from scipy.special import log_ndtr, ndtr, roots_hermitenorm, roots_legendre

pi=math.pi
sq=math.sqrt
D=sq(pi/2)
u0=4/(3*sq(2)*pi)
initial=np.array([u0,D*(D**2-1),-(D**2-1)/(2*sq(2)),1/u0**2,.75,1/sq(2)])
def phi(x):
    return np.exp(-.5*x*x)/sq(2*pi)

def solve(e,w,ng):
    nodes,weights=roots_legendre(ng)
    hz,hweights=roots_hermitenorm(20)
    hweights=hweights[None,:]/sq(2*pi)
    rho=1-e
    def residual(params,detail=False):
        u,b,C,L,N,H=params
        if u<=0 or N<=e**2*rho**2*H**2/u**2:
            return np.full(6,1e2)
        s=u/e
        chi=1/sq(2)+C*e**2
        nu=u*(D+b*e)
        k=rho*chi
        lam=w*L*e**3
        ll=lam+k*k
        # Integrate in standardized Y0, isolating |B| <= 12.
        stops=[-11,(-12-nu)/s,-nu/s,(12-nu)/s,11]
        R=np.zeros(9)
        for lo,hi in zip(stops[:-1],stops[1:]):
            y=(.5*(lo+hi)+.5*(hi-lo)*nodes)[:,None]
            weights2=weights[:,None]*.5*(hi-lo)*phi(y)*hweights
            B=nu+s*y
            h=w*e*(sq(N-e*e*rho*rho*H**2/u**2)*hz[None,:]-e*rho*H*y/u)
            A=(h-k*B)/sq(ll)
            alpha=k*np.exp(w*e)
            loga=np.log(alpha/sq(ll))+.5*(A-B)*(A+B)+log_ndtr(A)
            logK=np.logaddexp(log_ndtr(B),loga)
            P=np.exp(loga-logK)
            inv=phi(B)*np.exp(-logK)
            m=(P*(h-k*B)+alpha*inv)/ll
            psi=P*(lam*B+k*h)/ll-(1-k*alpha/ll)*inv
            # x-moments from the active integral. Cov(x,R*) = E x(B+kx)-m psi.
            xx=(P+(h-k*B)*m)/ll
            mh=xx-m*m
            mc=m*(B-psi)+k*xx
            for j,z in enumerate((mh,m*m,mc,m*psi,psi,psi*psi,P,logK,xx)):
                R[j]+=np.sum(weights2*z)
        r=np.array([(R[0]-1)/e,R[1]-s*s,(R[2]-chi)/e**2,
                   (R[3]+w*H*e)/(w*e),R[4]/(w*e**2),(R[5]-w**2*N*e**2)/(w*w*e**3)])
        if not detail:
            return r
        p=R[6]
        S=2*R[7]+p*math.log(p/alpha**2)
        p_id=lam*(1+s*s)-w*w*N*e**2-2*k*w*H*e+k*chi
        return p,S,max(abs(p-p_id),max(abs(r)))
    ans=root(residual,initial,tol=1e-9)
    p,S,err=residual(ans.x,True)
    assert err<3e-6 and 0<p<.5 and S>0
    return np.array([p,S,err])

print("Numerical integral with solved fields, not an enclosure")
print("epsilon   w       (p-p1)/e^2    limit       (S-l)/e^3   limit     max residual     refinement")
for e in [.04,.02,.01,.005]:
    a=brentq(lambda a:a*phi(a)-(e+a*a)*ndtr(-a),0,2,xtol=2e-15)
    p1=ndtr(-a)
    l=-p1*math.log1p(-e)
    for w in [-.5,.5,1.0]:
        p,S,err=solve(e,w,88)
        ref=max(abs(solve(e,w,68)[:2]-[p,S]))
        assert ref<2e-8
        print("%6.3f %5.1f   %12.7f %9.5f    %12.7f %9.5f   %9.2g   %9.2g"%
              (e,w,(p-p1)/e**2,.75*w,(S-l)/e**3,.75*(w-w*w),err,ref))

