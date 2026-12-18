"""Independent matrix regression diagnostic, not an interval proof."""
from dual import np,fun,initial,solve,cov,calc
from scipy.linalg import null_space

def regression(D,r,e,R,mom):
    s,t,nu,p,chi,eta,lam,T,theta,c,h,l,A,B,P,m,z,psi,X,mc,psic,W=D
    C0=np.array([[s*s,r*eta],[r*eta,T*T]])
    field=np.array([c,h,m,psi]).reshape(4,-1)
    G=(field*W.ravel())@field.T
    def side(v):
        uc,uh,um,up,vc,vh,vm,vp,alpha,beta,gamma,dP=v
        G6=np.block([[G,np.stack([v[:4],v[4:8]],axis=1)],
                     [v[:8].reshape(2,4),np.array([[1+alpha,chi+beta],[chi+beta,1-lam+gamma]])]])
        return np.linalg.cholesky(G6)
    def joint(v1):
        values=(v1,e*v1)
        axes=[side(v) for v in values]
        rows,targets,mask,ex=[],[],[],[]
        U=0.
        for i,j in ((0,1),(1,0)):
            C,H,M,ps,d,a=axes[i]
            Ct,Ht,Mt,pst,dt,at=axes[j]
            x=M+d
            g=C+ps+theta*M
            y=g+a+theta*d
            target=Ht-lam*Mt+theta*pst
            row=[];vals=[]
            for b in np.eye(6):
                row.append(np.outer(b,Mt/s).ravel())
                vals.append(b@g/s)
            for b in null_space(Mt[None]).T:
                row.append(np.outer(ps/T,b).ravel())
                vals.append(b@target/T)
            rad=dt@dt-(dt@Mt)**2/(s*s)
            for b in null_space(ps[None]).T:
                row.append(np.outer(b,dt).ravel())
                vals.append(b@(y-g))
            rows.append(np.array(row))
            targets+=vals
            mask+=[True]*11 + [False]*5
            U+=-.5*np.log(rad - r*r*(dt@pst-(dt@Mt)*eta/s**2)**2/(T*T-r*r*eta**2/s**2))
            J=p+values[i][-1]
            U+=.5*(a+ps)@(a+ps)+lam/2*x@x-H@x+.5*J*(np.log(J/p)-1)
        A=np.eye(32);mask=np.array(mask)
        A[:16,:16]=rows[0]@rows[0].T
        A[16:,16:]=rows[1]@rows[1].T
        A[:16,16:]=r*rows[0]@rows[1].reshape(16,6,6).transpose(0,2,1).reshape(16,-1).T
        A[16:,:16]=A[:16,16:].T
        obs=np.array(targets)
        U-=.5*(obs@np.linalg.solve(A,obs)-obs[mask]@np.linalg.solve(A[mask,:][:,mask],obs[mask]))
        return U
    center=joint(np.zeros(12))
    hess,cons,_,eig=calc(D,r,e,R)
    basis=null_space(cons)
    err=0
    rng=np.random.default_rng(841073)
    for k in range(16):
        v=basis@rng.standard_normal(basis.shape[1]); v/=np.linalg.norm(v)
        hs=.00015
        Q=lambda h:(joint(h*v)-2*center+joint(-h*v))/(2*h*h)
        fit=(4*Q(hs)-Q(2*hs))/3
        err=max(err,abs(fit-v@hess@v))
    print('r=%+.2f mode=%+i  max analytic vs numerical curvature error %.2g  top factor %.6f'%(r,e,err,eig[-1]))
    assert err<.0001

if __name__=='__main__':
    mom=fun(96);seed=initial
    for r in [0,-.25,-.45,.4]:
        seed,D=solve(mom,r,seed)
        R,J,Z=cov(r,D)
        for sign in [1,-1]:
            regression(D,r,sign,R,mom)
