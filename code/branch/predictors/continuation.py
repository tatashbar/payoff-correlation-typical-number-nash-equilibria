"""Exploration only. Direct six-moment root solve at D=1 with Gauss-Hermite nodes.
No certification of a nonzero radius or a transition in the game."""
import csv
from pathlib import Path
import numpy as np
from scipy.special import roots_hermitenorm, log_ndtr, expit
from scipy.optimize import root, minimize_scalar
from math import pi

def fun(order):
    t,w=roots_hermitenorm(order)
    W=w[:,None]*w[None,:]/(2*pi)
    X,Y=t[:,None],t[None,:]
    E=lambda F: np.sum(W*F)
    logJ=lambda a: np.log(2*pi)/2+a*a/2+log_ndtr(a)
    def moments(params,r,diag=False):
        # Independent variable p. Recover lambda by a direct Euler identity.
        s,t,v,p,chi,eta=params
        lam=(p+r*chi*(chi+2*eta))/(1+s*s-t*t)
        T=t*np.sqrt(lam)
        theta=r*chi
        c=s*X
        h=(r*eta/s)*X+np.sqrt(T*T-(r*eta/s)**2)*Y
        l=np.sqrt(lam+theta*theta)
        A=(h+theta*(v-c))/l
        B=v-c
        f,g=logJ(A)+np.log(np.sqrt(p)/l),logJ(B)
        P=expit(f-g)
        logK=np.logaddexp(f,g)-B*B/2-np.log(2*pi)/2
        m=P*(A+np.exp(-logJ(A)))/l
        slack=(1-P)*(B+np.exp(-logJ(B)))
        psi=B-slack-theta*m
        varx=(P+A*l*m)/(l*l)-m*m
        vary=1-P+B*slack-slack*slack
        xy=m*slack
        mc=xy-theta*varx
        psic=vary-2*theta*xy+theta**2*varx-1
        eq=np.array([E(m*m)-s*s,E(psi*psi)-T*T,E(psi),
                     E(P)-p,E(mc)-chi,E(m*psi)-eta])
        if not diag: return eq
        assert np.linalg.norm(eq,np.inf)<1e-9 and abs(E(varx)-1)<1e-8 and abs(E(psic)+lam)<1e-8, (r,eq,E(varx)-1,E(psic)+lam)
        assert abs(E(psi*(c+psi+theta*m))-E(m*(h-lam*m+theta*psi)))<1.e-8
        A0=E(psic**2)*(s/T)**2
        D0=E(varx**2)*(T/s)**2
        B0=E(mc**2)
        def test(logb):
            b=np.exp(logb)
            diag=(b*b*A0+D0/(b*b))/2+B0
            cross=np.sqrt(abs(r)/2)*(b*(A0+B0)+(D0+B0)/b)
            return np.linalg.eigvalsh([[diag,cross],[cross,abs(r)*(A0+D0+2*B0)]])[-1]
        result=minimize_scalar(test,method='bounded',bounds=(-5,5))
        return [2*E(logK),p,chi,eta,chi*(chi+2*eta),v/np.sqrt(1+s*s),
                result.fun,(1+abs(r))*(np.sqrt(A0*D0)+B0),np.linalg.norm(eq,np.inf)]
    return moments

initial=[.60377763599,.40105216413,.97029416842,.30350612382,.37754066492,-.01836175245]
