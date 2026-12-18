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
        return (s,t,v,p,chi,eta,lam,T,theta,c+np.zeros_like(h),h,l,A,B+np.zeros_like(h),P,m,slack,psi,varx,mc,psic,W)
    return moments

initial=[.60377763599,.40105216413,.97029416842,.30350612382,.37754066492,-.01836175245]
def solve(mom,r,seed):
    sol=root(lambda p:mom(p,r),seed,tol=1.e-11)
    assert max(abs(sol.fun))<1e-9
    return sol.x,mom(sol.x,r,True)

def cov(r,D):
    s,t,v,p,chi,eta,lam,T,theta,c,h,l,A,B,P,m,slack,psi,X,mc,psic,W=D
    E=lambda f:np.sum(W*f)
    xx=(P+A*l*m)/(l*l)
    zz=1-P+B*slack
    xxx=(2*m+A*l*xx)/(l*l)
    zzz=2*slack+B*zz
    xxxx=(3*xx+A*l*xxx)/(l*l)
    zzzz=3*zz+B*zzz
    # x,z,x²,z²,J
    XZ=np.array([m,slack,xx,zz,P])
    C=np.zeros((5,5,*P.shape))
    for i,j,value in [(0,0,xx),(0,2,xxx),(0,4,m),(1,1,zz),(1,3,zzz),(2,2,xxxx),(2,4,xx),(3,3,zzzz),(4,4,P)]:
        C[i,j]=C[j,i]=value
    C-=XZ[:,None]*XZ[None,:]
    # d=x-m,a=slack-z-theta*d
    F=np.array([c,h,m,psi])
    T0=np.zeros((12,5,*P.shape))
    T0[:4,0]=F;T0[4:8,0]=-theta*F;T0[4:8,1]=-F
    T0[8,0]=-2*m;T0[8,2]=1
    T0[9,0]=slack+2*theta*m;T0[9,1]=m;T0[9,2]=-theta
    T0[10,0]=-2*theta*(slack+theta*m);T0[10,1]=-2*(slack+theta*m)
    T0[10,2]=theta**2;T0[10,3]=1;T0[11,4]=1
    R=np.einsum('ijxy,jkxy,lkxy,xy->il',T0,C,T0,W,optimize=True)
    J=np.array([[E(mc**2),2*r*E(X*mc),E(X**2)],[E(mc*psic),r*E(X*psic+mc**2),E(X*mc)],[E(psic**2),2*r*E(mc*psic),E(mc**2)]])
    return R,J,r*E(mc*mc-X*psic)

def calc(D,r,e,R):
    s,t,v,p,chi,eta,lam,T,theta,*_=D
    L=np.array([[s*s,r*eta],[r*eta,T*T]])
    Li=np.linalg.inv(L)
    uc,uh,um,up,vc,vh,vm,vp,alpha,beta,gamma,dP=np.eye(12)
    U=np.array([um,r*up])
    ud=np.array([uc,uh]);va=np.array([vc,vh])
    delta=uc+r*chi*um +r*r*up-e*(chi*um+r*vm)
    sq=lambda x:np.outer(x,x)
    F=ud.T@Li@ud+2*e*U.T@Li@(va-chi*ud)-(1-lam-chi*chi)*U.T@Li@U-sq(delta)/((1-r*r)*s*s)
    F+=(lam-.5)*sq(alpha)+e*np.outer(alpha,gamma)+e*r/(1+e*r)*sq(beta-e*chi*alpha)+sq(dP)/(2*p)
    F=(F+F.T)/2
    U=np.array([uh-lam*um+theta*up-e*(vp+theta*up)]+([dP] if e==-1 else []))
    RR=R-R@U.T@np.linalg.solve(U@R@U.T,U@R)
    S=np.linalg.eigh(RR)
    L=S[1]*np.sqrt(S[0].clip(min=0))
    eig=np.linalg.eigvalsh(L.T@F@L)
    return F,U,RR,eig

if __name__=='__main__':
    mom=fun(96)
    for sign in [1,-1]:
        seed=initial
        for step in range(0,20):
            r=sign*step*.05
            seed,D=solve(mom,r,seed)
            R,J,Z=cov(r,D)
            vals=[calc(D,r,e,R)[-1] for e in [1,-1]]
            print('% .2f'%r,'Rmin %.3g'%np.linalg.eigvalsh(R)[0],'K %s'%np.round(np.linalg.eigvals(J),4),'theta %.3f'%Z,'max',*(np.round(v[-3:],4) for v in vals))
