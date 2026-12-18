"""Check the anchor inputs of the four-variable lower test and the tower exclusion at r = -9/20
against results/dual/dual_intervals.txt, results/local_check.txt and results/obstruction.txt.
Only exact rationals and the Python standard library are used.
The interval enclosures that produced these files are inputs and are not re-proved here.
"""
from fractions import Fraction as Q
from pathlib import Path
import re
from math import factorial, comb
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")
root=Path(__file__).resolve().parents[2]/"results"
class Box:
    def __init__(self,a,b=None):
        self.a=Q(a)
        self.b=Q(a if b is None else b)
        assert self.a<=self.b
    def __add__(self,other):
        t=asbox(other)
        return Box(self.a+t.a,self.b+t.b)
    __radd__=__add__
    def __neg__(self): return Box(-self.b,-self.a)
    def __sub__(self,t): return self + (-asbox(t))
    def __rsub__(self,t): return (-self) + t
    def __mul__(self,t):
        t=asbox(t)
        p=[x*y for x in [self.a,self.b] for y in [t.a,t.b]]
        return Box(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(self,z):
        z=asbox(z)
        assert z.a*z.b>0
        return self*Box(1/z.b,1/z.a)
    def __rtruediv__(self,z):return asbox(z)/self
    def __pow__(self,n):
        assert isinstance(n,int) and n>0
        return self if n==1 else self*(self**(n-1))
    def test(self,lo,hi,txt):
        assert Q(lo)<self.a and self.b<Q(hi), (txt,str(self.a),str(self.b))
        print('PASS',txt,'in',lo,hi)
def asbox(x):return x if isinstance(x,Box) else Box(x)
def parse(f,key):
    match=re.search('^'+re.escape(key)+r' \[([^,]+), ([^\]]+)\]',(root/f).read_text(),re.M)
    # Widen binary64 decimal printouts before rational conversion.
    a,b=map(Q,match.groups())
    pad=Q(1,10**15)
    return Box(a-pad,b+pad)
parse('local_check.txt','RS functional').test('.27724911574','.27724911592','S(0)')
lines=(root/'dual/dual_intervals.txt').read_text().splitlines()
assert lines[0]=='anchor -9 20'
def hexbox(line):
    tag,a,b=line.split()
    assert tag=='bbox'
    return Box(Q.from_float(float.fromhex(a)),Q.from_float(float.fromhex(b)))
s,t,v,lam,chi,eta=map(hexbox,lines[1:7])
for value,lo,hi,name in [
 (s,'.75689','.75690','s'),(t,'.48312','.48313','t'),
 (v,'.76304','.76305','nu'),(lam,'.16978','.16979','lambda'),
 (chi,'.52413','.52414','chi'),(eta,'-.03466','-.03465','eta')]:
    value.test(lo,hi,name)
r=Q(-9,20)
q=s*s
mu=lam*t*t
theta=r*chi
k=-theta
p=lam*(1+q-t*t)-theta*(chi+2*eta)
l2=lam+k*k
A0,D0,B0=[parse('obstruction.txt',x) for x in ('A0','D0','B0')]
a0sq=k*k*v*v/l2
varA=((theta*s-r*eta/s)**2+mu-(r*eta/s)**2)/l2
varA.test(0,'.36','Var A')
(varA+a0sq).test(0,'.96','E A^2')
(q+v*v).test(0,'1.17','E B^2')
p.test('.334','.335','p')
V=1-lam
V.test('.830','.831','V')
(V-2*k*chi+k*k).test(0,'.64','E Y^2')
(mu/k**2).test(0,Q('.85')**2,'mu/k^2')
(l2/k**2).test(Q('2.012')**2,Q('2.014')**2,'l^2/k^2')
(p/k**2).test(Q('2.45')**2,Q('2.46')**2,'p/k^2')
D2=D0*q/mu
A2=A0*mu/q
D2.test(0,'1.65','E H^2')
A2.test(0,'.082','E(K-1)^2')
(A2+2*V-1).test(0,'.75','E K^2')
B0.test('.348','.35','E C^2')
((Q('.36')+k*k)*(1+varA)/l2).test(0,'2.53','active second moment coefficient')
def moment(scale,add):
    c=scale/100000
    return scale**3*sum(comb(3,j)*add**(3-j)*2**j*factorial(j)/(1-2*c)**(1+j) for j in range(4))
assert moment(Q('2.53'),0)+moment(Q('2.2'),1)<1650
assert Q('2.74')**3*1650*29/Q(10**7*6)<Q('.0175')
for x,y in [('.073','.23'),('.178','.40')]:
    assert 4*(Q(x)-Q('.03'))*Q('.407')>Q(y)**2
assert Q('.0175')*Q('1.70')<Q('.03')
assert Q('.091')-Q('.021')-Q('.019')-10*Q('.001415')*(Q('.43')/Q('.577')+Q('.83')*Q('2.237'))>0
print('PASS weighted Taylor bound, two quadratic margins and near-coincidence slack')
