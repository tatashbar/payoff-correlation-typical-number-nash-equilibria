"""Algebraic checks and direct finite-dimensional regression diagnostics.
The diagnostics use synthetic directions. No sampling theorem depends on them.
"""
import numpy as np
import sympy as s
from scipy.linalg import null_space

p,a,t,r=s.symbols('p a t r',real=True)
h2=p*a**2
c=r/(1+r)
lost=h2-(h2*(1-p+c*h2*t*t)-2*c*h2**2*t*t+c**2*h2**2*t*t)
assert s.factor(lost-p**2*a**2*(1+r*(a*t/(1+r))**2))==0
d,z=s.symbols('d z',real=True)
loss=4*d*d+8*(d+s.Rational(1,8))**2/(s.pi**2-2)
assert s.simplify(loss.subs(d,(1-4/s.pi**2)/8)-s.Rational(1,16))==0
assert s.simplify(loss.subs(d,-s.Rational(1,8))-s.Rational(1,16))==0
assert s.simplify((4*d*d+(8/s.pi)*(d+s.Rational(1,8))*z-(2-4/s.pi**2)*z*z).subs(d,-z/s.pi)-z/s.pi+2*z*z)==0
print('PASS exact deficit, profile optimization and both support endpoints')
rng=np.random.default_rng(435982)
worst=0
def check(x,y,atol=5e-11):
    global worst
    diff=np.max(abs(x-y))
    worst=max(worst,diff)
    assert diff<atol, diff
def unit(n):
    v=rng.random(n)
    return v/np.linalg.norm(v)
for n in (3,6,10):
    e=np.ones(n)/np.sqrt(n)
    I=np.eye(n)
    for r in (-1.,-.95,-.5,0.,.42,.9,1.):
        x,y=unit(n),unit(n)
        X,Y=np.outer(x,x),np.outer(y,y)
        q,h=e@x,e@y
        # Explicit maps on independent A and innovation entries in row-major order.
        def maps(x,y):
            f=np.kron(I,y)
            g=np.kron(x,I)
            return np.block([[f,np.zeros_like(f)],[r*g,np.sqrt(1-r*r)*g]])
        Z=maps(x,y)
        Q=maps(e,e)
        P=np.linalg.pinv(Z)
        C=Q@(np.eye(Z.shape[1])-P@Z)@Q.T
        xy=r*np.outer(e-q*x,e-h*y)
        check(C,np.block([[(1-h*h)*(I-r*r*X),xy],[xy.T,(1-q*q)*(I-r*r*Y)]]))
        obs=Z@rng.normal(size=Z.shape[1])
        v,w=np.split(obs,2)
        check(Q@P@obs,np.r_[h*v+r*x*(e@w-h*y@w),q*w+r*y*(e@v-q*x@v)])
print('PASS direct quality regression at 21 configurations including both endpoints, max abs error %.3g'%worst)
worst=0
cases=0
def outer(x,y,z):
    return np.kron(np.kron(x,y),z)
for k in (4,8):
    n=2*k
    for a1,a2 in [(0,0),(0,k),(1,1),(k-1,k-1),(k//2,k),(k,k//2)]:
        for r in (.01,.65,.99,1-1e-13):
            sigma=np.sqrt(1-r*r)
            ac=np.array([1.,0.])
            bc=np.array([r,sigma])
            U=[]; vals=[]; shifts=[]
            for b in [0,1]:
                I=np.eye(n)[:,b*(k-a1):b*(k-a1)+k]
                J=np.eye(n)[:,b*(k-a2):b*(k-a2)+k]
                x0=1+rng.uniform(-.03,.03,k)
                y0=1+rng.uniform(-.03,.03,k)
                x0/=np.linalg.norm(x0)
                y0/=np.linalg.norm(y0)
                x,y=I@x0,J@y0
                E,F=I@null_space(x0[None,:]),J@null_space(y0[None,:])
                w=2*np.sqrt(k)+rng.uniform()
                h=(1-r)*w/sigma+rng.uniform()
                t=w/x.sum()
                u=(r*w+sigma*h)/y.sum()
                H=outer(I.sum(1)-x.sum()*x,y,ac)*t+outer(x,J.sum(1)-y.sum()*y,bc)*u+outer(x,y,[w,h])
                D=np.stack([outer(f,y,ac) for f in E.T]+[outer(x,f,bc) for f in F.T]+[outer(x,y,j) for j in np.eye(2)])
                check(D@D.T,np.eye(2*k))
                check(D.T@(D@H),H)
                check(np.stack([outer(s,y,ac) for s in I.T])@H,t)
                check(np.stack([outer(x,s,bc) for s in J.T])@H,u)
                U.append(D);vals.extend(D@H);shifts.append(H)
            D=np.vstack(U)
            R=U[0]@U[1].T
            sign,logdet=np.linalg.slogdet(D@D.T)
            assert sign==1
            check(logdet,np.linalg.slogdet(np.eye(2*k)-R@R.T)[1],2e-8)
            n2=np.dot(vals,vals)
            Hsum=shifts[0]+shifts[1]
            assert vals@np.linalg.solve(D@D.T,vals)+1e-8>=n2**2/(Hsum@Hsum)
            cases+=1
print('PASS sparse pin basis, Gram determinant and common-projection bound in %d cases up to 1-1e-13, max abs error %.3g'%(cases,worst))

