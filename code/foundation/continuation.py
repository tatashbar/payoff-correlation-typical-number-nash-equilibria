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
def solve(mom,r,seed):
    sol=root(lambda p:mom(p,r),seed,tol=1.e-11)
    return sol.x,mom(sol.x,r,True)
def scan(order):
    mom=fun(order)
    out=[]
    for sign in [1,-1]:
        p=initial
        for step in range(0,81):
            r=sign*step/100
            p,data=solve(mom,r,p)
            if sign==1 or step: out.append([r]+data)
    return sorted(out)

def main():
    rows=scan(64)
    ref=scan(96)
    keys=['r','S_candidate','p_candidate','chi','eta','envelope_derivative','unit_threshold','original_test','balanced_test','max_abs_residual']
    print("Floating point continuation; the log-count identification is local only.")
    print(*keys)
    for z in ref:
        if round(z[0]*100)%10==0: print(*["%.10g"%a for a in z])
    print("Max |difference| of S,p for 64 and 96 nodes",np.amax(np.abs(np.array(rows)[:,1:3]-np.array(ref)[:,1:3]),axis=0))
    for sign in [-1,1]:
        for ix in [-3,-2]:
            fail=[(abs(row[0]),row) for row in ref if row[0]*sign>0 and row[ix]>=1]
            if fail:
                _,data=min(fail)
                print("First sampled failure",keys[ix],data[0],data[ix])
            else: print("No sampled failure",keys[ix],"sign",sign)
    m=fun(96)
    h=1.e-4
    slope=(np.array(solve(m,h,initial)[1][:2])-np.array(solve(m,-h,initial)[1][:2]))/(2*h)
    assert abs(slope[0]-.12867233720)<1.e-7 and abs(slope[1]+.0372510375)<1.e-7
    print("Independent central difference for S,p",slope)
    curvature=(solve(m,h,initial)[1][4]-solve(m,-h,initial)[1][4])/(2*h)
    assert abs(curvature+.154937668)<1.e-7
    print("Central difference for the derivative of the envelope",curvature)
    with open(Path('continuation.csv'),'w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(keys)
        wr.writerows(ref)
if __name__=='__main__': main()

