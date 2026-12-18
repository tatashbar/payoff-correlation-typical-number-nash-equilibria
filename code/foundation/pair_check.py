#!/usr/bin/env python3
"""Small deterministic floating-point checks of the pair-law calculations.

Run with Python 3 and NumPy.  This is a diagnostic, not an interval proof.
The variance unit is 1 per entry, with unit projection vectors.
"""
import numpy as np

def conditional(n, r, ell, k):
    # Two matrices, each written as a map to the side that receives its scores.
    I = np.eye(n*n)
    T = I.reshape(n*n,n,n).transpose(0,2,1).reshape(n*n,n*n)
    prior = np.block([[I,r*T],[r*T,I]])
    U = np.eye(n)[0]
    V = ell*U+np.sqrt(1-ell*ell)*np.eye(n)[1]
    obs = np.vstack([np.kron(np.eye(n),U), k*np.kron(V,np.eye(n))])
    obs = np.kron(np.eye(2),obs)
    noise = np.diag(np.tile(np.repeat([0.,1-k*k],n),2))
    cross = obs@prior
    return prior-cross.T@np.linalg.solve(cross@obs.T+noise,cross)

def rectangular(r,ell,k):
    # m on two axes, p on two axes in the transposed opposite matrix.
    I = np.eye(2)
    prior = np.block([[I,r*I],[r*I,I]])
    obs = np.array([[0,0,1,0],[k*ell,k*np.sqrt(1-ell*ell),0,0]])
    cross = obs@prior
    C = prior-cross.T@np.linalg.solve(cross@obs.T+np.diag([0.,1-k*k]),cross)
    return C[:2,:2], C[:2,3], C[3,3]

def inputs(n,u,h):
    d = np.zeros((2,2,n))
    d[:,0,2]=1
    d[:,1,2]=u
    d[:,1,3]=np.sqrt(1-u*u)
    x=d.copy()
    x[:,:,1]=h
    return x,d

def direct(n,r,ell,k,t,u,h):
    x,d=inputs(n,u,h)
    obs=np.zeros((4*n,4*n*n))
    for a in range(2):
        for i in range(2):
            s=2*a+i
            obs[s*n:(s+1)*n,s*n*n:(s+1)*n*n]=np.kron(np.eye(n),x[1-i,a])
    C=np.kron(np.array([[1,t],[t,1]]), conditional(n,r,ell,k))
    return obs@C@obs.T

def blocks(n,r,ell,k,t,u,h):
    x,d=inputs(n,u,h)
    A,b,w=rectangular(r,ell,k)
    axis=conditional(2,r,ell,k)[1::2,1::2] # output axes, input index 1
    C=np.zeros((4*n,4*n))
    ref=np.zeros_like(C)
    for a in range(2):
        for i in range(2):
            j=1-i
            s=(2*a+i)*n
            for c in range(2):
                tau=1 if a==c else t
                m=(2*c+i)*n
                q=(2*c+j)*n
                g=1 if a==c else u[j]
                C[s+2:s+n,m+2:m+n]=tau*(g+w*h[j,a]*h[j,c])*np.eye(n-2)
                ref[s+2:s+n,m+2:m+n]=C[s+2:s+n,m+2:m+n]
                C[s:s+2,m:m+2]=tau*(g*A+h[j,a]*h[j,c]*axis[:2,:2])
                ref[s:s+2,s:s+2]=A
                C[s:s+2,q:q+2]=tau*h[j,a]*h[i,c]*axis[:2,2:]
                C[s+2:s+n,q+2:q+n]=tau*r*np.outer(d[i,c,2:],d[j,a,2:])
                C[s+2:s+n,q:q+2]=tau*h[j,a]*np.outer(d[i,c,2:],b)
                C[q:q+2,s+2:s+n]=C[s+2:s+n,q:q+2].T
    return C,ref,d

def ratio(C,v):
    # Log density ratio to product of copy marginals, split into
    # normalization and quadratic terms.
    n=v.size//2
    def terms(A,w):
        s,ld=np.linalg.slogdet(A)
        assert s>0
        return -.5*np.array([ld,w@np.linalg.solve(A,w)])
    return terms(C,v)-terms(C[:n,:n],v[:n])-terms(C[n:,n:],v[n:])

def projected(C,R,d,y):
    n=d.shape[2]
    obs=np.zeros((16,4*n))
    for a in range(2):
        for i in range(2):
            s=2*a+i
            obs[s*4:s*4+4,s*n:s*n+n]=np.vstack([np.eye(n)[:2],d[i]])
    return ratio(obs@C@obs.T,obs@y)-ratio(obs@R@obs.T,obs@y)

def main():
    n=7
    rng=np.random.default_rng(481731)
    h=rng.normal(size=(2,2))*.12
    y=rng.normal(size=4*n)
    maxcov=maxratio=maxlog=0.
    cases=0
    for r in [-.71,0,.41]:
        for k in [.31,.992]:
            for ell in [-.62,.31]:
                for t in [-1.,-.5,0.,.8,1.]:
                    for u in map(np.array,[(.25,-.15),(-.73,.69)]):
                        full=direct(n,r,ell,k,t,u,h)
                        C,R,d=blocks(n,r,ell,k,t,u,h)
                        maxcov=max(maxcov,np.max(np.abs(full-C)))
                        maxratio=max(maxratio,np.max(np.abs(
                            ratio(full,y)-ratio(R,y)-projected(C,R,d,y))))
                        C,R,d=blocks(n,r,ell,k,t,u*0,h*0)
                        maxlog=max(maxlog,abs(projected(C,R,d,y)[0]+np.log1p(-r*r*t*t)))
                        cases+=1
    assert maxcov<1.e-11 and maxratio<1.e-8 and maxlog<1.e-10
    print('PASS: %d direct covariance and likelihood checks including t = +/-1.' % cases)
    print('Max absolute errors: covariance < 1e-11, likelihood terms < 1e-8, central log factor < 1e-10.')
    # Check the cancellation of all order-two axis terms at u=c=0.
    z=np.zeros((2,2,n))
    for a in range(2):
        z[a,:,2+a]=[.36,.42]
    axis=rng.normal(size=(2,2,2))
    err=[]
    for eps in [.08,.04,.02,.01]:
        z[:,:,:2]=eps*axis
        C,R,d=blocks(n,.46,-.52,.9,-1.,np.zeros(2),eps*h)
        err.append(abs(projected(C,R,d,z.ravel())[1]))
    ratios=np.array(err[:-1])/np.array(err[1:])
    assert np.all((ratios>14)&(ratios<18))
    print('PASS: axis error at zero cross-products decayed by a factor between 14 and 18 on three successive halvings.')
    print('Numerical diagnostics only.')
if __name__=='__main__':
    main()
