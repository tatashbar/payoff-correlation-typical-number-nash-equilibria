"""Exact rational checks for optimized local curvature. No NumPy is needed."""
from fractions import Fraction as Q
import sys

def check(test):
    if not test:
        raise ArithmeticError('failed inequality')

class I:
    def __init__(self, a, b=None):
        if isinstance(a,I):
            self.lo,self.hi=a.lo,a.hi
            return
        self.lo,self.hi=Q(a),Q(a if b is None else b)
        check(self.lo<=self.hi)
    def __neg__(self): return I(-self.hi,-self.lo)
    def __add__(self,other):
        b=I(other)
        return I(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__
    def __sub__(self,other): return self+(-I(other))
    def __rsub__(self,other): return I(other)+(-self)
    def __mul__(self,other):
        b=I(other)
        v=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,other):
        b=I(other);check(b.lo>0)
        return self*I(1/b.hi,1/b.lo)
    def __rtruediv__(self,other):return I(other)/self
    def mid(self):return (self.lo+self.hi)/2
    def rad(self):return (self.hi-self.lo)/2

def envelope(A,sign):
    n=len(A)
    return [[A[i][j].mid() + (sign*sum(x.rad() for x in A[i]) if i==j else 0)
             for j in range(n)] for i in range(n)]

def inverse(A, invert=True):
    n=len(A)
    check(A==[list(row) for row in zip(*A)])
    M=[list(row)+[Q(i==j) for j in range(n)] for i,row in enumerate(A)]
    pivots=[]
    for k in range(n):
        v=M[k][k]
        check(v>0)
        pivots.append(v)
        M[k]=[a/v for a in M[k]]
        for j in range(n):
            if j!=k:
                w=M[j][k]
                M[j]=[a-w*b for a,b in zip(M[j],M[k])]
    if not invert:return min(pivots)
    return [row[n:] for row in M]

def certify(r,data,R):
    s,t,nu,lam,chi,eta=data
    mu=lam*t*t
    q=s*s
    theta=r*chi
    p=lam*(1+q-t*t)-theta*(chi+2*eta)
    check(p.lo>0 and p.hi<Q(1,2) and nu.lo>0)
    check((mu*q-eta*eta).lo>0 and (lam-mu).lo>0)
    check((1-lam-chi*chi).lo>0)
    def prod(a,b):return (mu*a[0]*b[0]+q*a[1]*b[1]-r*eta*(a[0]*b[1]+a[1]*b[0]))/(q*mu-r*r*eta*eta)
    top=inverse(envelope(R,1))
    print('r =',r,'positive covariance, minimum Schur pivot above',int(inverse(envelope(R,-1),False)*10**6),'x 10^(-6)')
    for e in [1,-1]:
        # Eliminate the fields constraint v_psi, and the odd-mode label mean.
        dim=11 if e==1 else 10
        def val(z):
            uc,uh,um,up,vc,vh,vm,alpha,beta,gamma,dP=z if e==1 else z+[0]
            vp=e*(uh-lam*um+theta*up)-theta*up
            U=[um,r*up]
            delta=uc+theta*um+r*r*up-e*(chi*um+r*vm)
            F=prod([uc,uh],[uc,uh])+2*e*prod(U,[vc-chi*uc,vh-chi*uh])
            F-= (1-lam-chi*chi)*prod(U,U)+delta*delta/((1-r*r)*q)
            F+= (lam-Q(1,2))*alpha*alpha+e*alpha*gamma+e*r/(1+e*r)*(beta-e*chi*alpha)*(beta-e*chi*alpha)+dP*dP/(2*p)
            A=[uc,uh,um,up,vc,vh,vm,vp,alpha,beta,gamma,dP]
            pos=[k for k,v in enumerate(A) if isinstance(v,I) or v]
            penalty=sum(A[i]*A[j]*top[i][j] for i in pos for j in pos)
            return Q(93,100)*penalty - F
        E=[[int(i==j) for j in range(dim)] for i in range(dim)]
        H=[[I(0) for _ in range(dim)] for _ in range(dim)]
        for i in range(dim):
            H[i][i]=val(E[i])
            for j in range(i):
                z=[a+b for a,b in zip(E[i],E[j])]
                H[i][j]=H[j][i]=(val(z)-H[i][i]-H[j][j])/2
        H=[[I(Q((z.lo*2**60).__floor__(),2**60),Q((z.hi*2**60).__ceil__(),2**60)) for z in row] for row in H]
        low=inverse(envelope(H,-1),False)
        print('  sign',e,'minimum Schur pivot above',int(low*10**6),'x 10^(-6) for factor 0.93')

def run(path):
    rows=iter(open(path,encoding='ascii'))
    def read(key):
        code,left,right=next(rows).split()
        check(code==key)
        return I(Q(float.fromhex(left)),Q(float.fromhex(right)))
    for a,b in [(-9,20),(-1,4),(2,5)]:
        check(next(rows).split()==['anchor',str(a),str(b)])
        data=[read('bbox') for _ in range(6)]
        R=[[0]*12 for _ in range(12)]
        for i in range(12):
            for j in range(i,12):R[i][j]=R[j][i]=read('cov')
        certify(Q(a,b),data,R)
    check(next(rows,None) is None)
    print('PASS: both constrained Hessians at three isolated scalar solutions')

if __name__=='__main__':run(sys.argv[1])
