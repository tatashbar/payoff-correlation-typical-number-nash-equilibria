"""All inequalities use rational arithmetic."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")
M=lambda i:F(i,1000)
@lru_cache(None)
def C(x,y,z):
    # (l*A, f*B, G), absolute
    s=[M(600),M(350),M(1000),M(2600)]
    return sum(comb(3,i)*comb(3-i,j)*x**i*y**(3-i-j)*z**j*s[i]*s[i+j] for i in range(4) for j in range(4-i))
@lru_cache(None)
def err(a,b,z,l=False):
    x=M(300)*abs(a);y=M(1001)*abs(b);z=abs(z)
    return C(x,y,z)/300+(M(4100)*x+M(2200)*y+M(2200)*z)**4/(7500 if l else 60000)
def v(a,b):
    L=abs(M(218)*a-M(122)*b)+M(6)*abs(a)+M(10)*abs(b)
    q=-M(225)*a*a+M(47)*b*b+M(105)*a*b+M(1)*abs(a*b)
    check=(M(800)-M(300))*L-(M(800)**2-M(300)**2)*M(447)+err(a,b,M(800))+err(a,b,M(300),True)-C(M(300)*abs(a),M(1001)*abs(b),M(300))/150
    r=max(L*z-M(447)*z*z+err(a,b,z) for z in [F(i,50) for i in range(41)])
    return q+r,check
if __name__=="__main__":
    checks=[];d=[]
    for j in range(-50,51):
        a,b=F(1),F(j,50)
        s,t=v(a,b);e,f=v(b,a)
        d.append((s+e,j));checks.extend([t,f])
    interp=(M(225)+2*M(447))*F(1,50)**2/4
    assert max(checks)<-F(7,1000) and max(d)[0]<-F(93,1000) and max(d)[0]+interp<-F(8,100)
    print("boundary and sum",float(max(checks)),float(max(d)[0]),max(d)[1])
