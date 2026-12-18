"""Small floating-point checks of Section 'Letting the correlation tend to one'.

These compare Gaussian conditioning in the full space with the finite
formula, and test the exceptional rank on the pinned coordinates. They do
not test the asymptotic uniform estimates.
"""
import numpy as np
from scipy.linalg import block_diag, eigvalsh

rng=np.random.default_rng(53819364)
n=11
k=4
I=np.eye(n)
def check_cross(r,t):
    D=[np.linalg.qr(rng.normal(size=(n,2)))[0] for i in (0,1)]
    d=[]
    for i in (0,1):
        u=rng.uniform(-.2,.2)
        d.append(D[i] @ np.array([[1,u],[0,np.sqrt(1-u*u)]]))
    # Orthogonal projections onto (s,c), then +/- pairs in copy order.
    Q=np.zeros((8,4*n))
    for a in (0,1):
        for e in (0,1):
            row=a+2*e
            Q[row,2*a*n:(2*a+1)*n]=d[0][:,a]
            Q[row,(2*a+1)*n:(2*a+2)*n]=(-1)**e*d[1][:,a]
            Q[row+4,2*a*n:(2*a+1)*n]=d[0][:,1-a]
            Q[row+4,(3-2*a)*n:(4-2*a)*n]=np.sign(t)*(-1)**e*d[1][:,a]
    Q/=np.sqrt(2)
    def scores(corr):
        ops=[]
        for a in (0,1):
            f=np.kron(I,d[1][:,a])
            g=np.kron(d[0][:,a],I)
            ops.append(np.block([[f,0*f],[corr*g,np.sqrt(1-corr*corr)*g]]))
        op=np.vstack([np.c_[ops[0],0*ops[0]],np.c_[t*ops[1],np.sqrt(1-t*t)*ops[1]]])
        return op @ op.T
    cov,cov0=scores(r),scores(0)
    single=block_diag(cov[:2*n,:2*n],cov[2*n:,2*n:])
    # Draw from the true full covariance so the small eigenmodes
    # are comparable to their own conditional scale.
    y=np.linalg.cholesky(cov)@rng.normal(size=4*n)
    w=Q@y
    K,K0=Q@cov@Q.T,Q@cov0@Q.T
    lam,mu=1-r,1-r*abs(t)
    J=np.diag(np.repeat([1,lam**(-.5),1,mu**(-.5)],2))
    def ld(C):
        sign,val=np.linalg.slogdet(C)
        assert sign>0
        return val
    def log(C):
        return -.5*(y@np.linalg.solve(C,y)+ld(C))
    direct=log(cov)-log(single)-log(cov0)+log(np.eye(4*n))-np.log(lam)-.5*w[2:4]@w[2:4]/lam
    JKJ=J@K@J
    compressed=(np.log((1+r)/(lam*mu))+.5*(ld(K0)-ld(JKJ))
                +.5*(w@np.linalg.solve(K0,w)-w[:4]@w[:4]+w[:2]@w[:2]/(1+r)
                      -(J@w)@np.linalg.solve(JKJ,J@w)))
    assert abs(direct-compressed)<2.e-6
    return abs(direct-compressed)

def check_pins(a,b,t):
    P=[I-Q@Q.T for Q in (np.linalg.qr(rng.normal(size=(n,2)))[0] for i in (0,1))]
    rows=[]
    for z in (0,1):
        mats=[P[i][:,z*(k-o):z*(k-o)+k] for i,o in enumerate((a,b))]
        X,Y=[B@rng.uniform(.9,1.1,k) for B in mats]
        rows.append((np.kron(mats[0].T,Y),np.kron(X,mats[1].T)))
    def pc(r):
        ops=[np.block([[f,0*f],[r*g,np.sqrt(1-r*r)*g]]) for f,g in rows]
        op=np.vstack([np.c_[ops[0],0*ops[0]],np.c_[t*ops[1],np.sqrt(1-t*t)*ops[1]]])
        return op@op.T
    # Relative to the unpaired game, common payoffs have exactly two
    # deterministic self relations whenever directions and supports differ.
    vals=eigvalsh(pc(1),pc(0))
    assert np.max(np.abs(vals[:2]))<1.e-7 and vals[2]>1.e-7
    assert np.linalg.matrix_rank(pc(1)-pc(0),tol=1.e-8)<=8
    return vals[2]
errs=[check_cross(r,t) for _ in range(4) for r in (0,.42,.999,1-1.e-7)
      for t in (-1,-.94,.3,.97,1)]
gaps=[check_pins(a,b,t) for a in range(k+1) for b in range(k+1) if a+b<2*k
      for t in (-1.,-.27,.8,1.)]
print("PASS full vs projected log contrast, %d tests, maximum error %.3g"%(len(errs),max(errs)))
print("PASS exactly two pinned null modes and at most eight changed modes, %d tests, smallest third eigenvalue %.3g"%(len(gaps),min(gaps)))

