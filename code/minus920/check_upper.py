#!/usr/bin/env python3
"""Rational enclosures for the tower localization at r=-9/20.
Run with the standard Python 3 library. Optionally supply the path of
results/branch.txt to compare the transcribed panel bounds to its output.
The enclosures in results/local_check.txt and results/branch.txt are inputs, not re-proved here.
"""
from fractions import Fraction as F
from math import isqrt, factorial
from sys import argv
import re
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")

# code/branch/certify.cpp prints 6 significant digits.
w = [10]*10+[15]*10+[25]*8
sp = [238992,235409,231886,228424,225021,221679,218395,215171,212006,208899,
      206066,201588,197236,193008,188900,184909,181033,177268,173611,170060,
      166883,161332,156044,151004,146198,141614,137240,133064]
ds = [-351160,-345245,-339336,-333444,-327579,-321750,-315964,-310228,-304548,-298931,
      -289781,-281693,-273782,-266056,-258523,-251186,-244048,-237110,-230374,-223837,
      -212345,-202510,-193187,-184356,-175997,-168089,-160607,-153531]
if len(argv)>1:
    rs = [(int(k),F(a)*10**6,F(b)*10**6) for k,a,b in
          re.findall(r'^D (-?\d+) Sp=[^:]+:([-\d.]+) Spp=([-\d.]+)',open(argv[1]).read(),re.M)
          if -450<=int(k)<0]
    assert rs==[(-450+sum(w[:i]),sp[i],ds[i]) for i in range(len(w))]
    print("Printed derivative bounds in branch.txt agree.")
assert sum(w)==450
s0 = F('.27724911574') - sum(F(h,1000)*F(s+1,10**6)+F(h*h,2*10**6)*F(b+1,10**6)
                                   for h,s,b in zip(w,sp,ds))
assert s0>F('.19785')
print('Root and continuation enclosures imply S >',s0)

# Rational interval arithmetic, outward rounding to 30 decimal places.
one=10**30
def down(x): return F(x*one//1,one)
def up(x): return -down(-x)
class I:
    def __init__(self,a,b=None):
        if isinstance(a,I):
            self.l,self.h=a.l,a.h
        else:
            self.l,self.h=down(F(a)),up(F(a if b is None else b))
        assert self.l<=self.h
    def __add__(self,y):
        y=I(y)
        return I(self.l+y.l,self.h+y.h)
    __radd__=__add__
    def __neg__(self): return I(-self.h,-self.l)
    def __sub__(self,y): return self+(-I(y))
    def __rsub__(self,y): return -self+y
    def __mul__(self,y):
        y=I(y)
        z=self.l*y.l,self.l*y.h,self.h*y.l,self.h*y.h
        return I(min(z),max(z))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=I(y)
        assert y.l>0
        return self*I(1/y.h,1/y.l)
    def __rtruediv__(self,y): return I(y)/self
    def __pow__(self,n):
        assert isinstance(n,int) and n>=0
        return I(1) if n==0 else self*self**(n-1)
    def __lt__(self,y): return self.h<I(y).l
    def __gt__(self,y): return self.l>I(y).h
    def __repr__(self): return str((float(self.l),float(self.h)))

tiny=I('-1e-24','1e-24')
def sqrt(x):
    x=I(x)
    return I(F(isqrt(x.l*one**2//1),one),F(isqrt(x.h*one**2//1)+1,one))
def exp(x):
    x=I(x)
    assert -2<=x.l<=x.h<=2 and F(9*2**40,factorial(40))<tiny.h
    s=I(1)
    for j in range(39,0,-1): s=1+x*s/j
    return s+tiny
def log(x):
    z=(x-1)/(x+1)
    assert F('-0.3333333334')<z<F('0.3333333334') and F(34,100)**55*3<tiny.h
    s=I(0)
    for j in range(53,0,-2): s=1/I(j)+s*z*z
    return 2*z*s+tiny
def atan_inv(k):
    s=sum(F((-1)**n,(2*n+1)*k**(2*n+1)) for n in range(24))
    return I(s,s+F(1,49*k**49))
pi=16*atan_inv(5)-4*atan_inv(239)
Z=1/sqrt(2*pi)
def phi(x): return Z*exp(-x*x/2)
def Phi(x):
    assert -2<x<2
    # integrate exp(-t^2/2) term by term
    x=I(x)
    s=I(0)
    for j in range(39,-1,-1): s=I(F(1,(2*j+1)*factorial(j)))-x*x*s/2
    return F(1,2)+Z*x*s+tiny

t=F('.576362147012')
a=F('.787827901336')
k=F(9,11)
b=F(9,29)
d=-k*a*t*t
g=t*(1+k*a*a)
l=F('.831304522353')
def active_mom(lam):
    v=d/sqrt(lam)
    u=(v+phi(v)/Phi(v))/sqrt(lam)
    return u,(1+d*u)/lam
assert active_mom(l-F('1e-10'))[1]>1 and active_mom(l+F('1e-10'))[1]<1
mean=active_mom(I(l-F('1e-10'),l+F('1e-10')))[0]
assert a-F('1e-9')<mean<a+F('1e-9')
v=d/sqrt(l)
C=log(2*Phi(v))-log(I(l))/2+v*v/2+(I(l)-1)/2
B=C-d*a-t*g/2
assert B+F('2e-9')<F('-.25153594')
print("Tilted half-normal mean and exponent enclosed.")

# Positivity tests. M=3/2 leaves one quarter of the active loss.
M=F(3,2)
for x in [0,1]:
    assert 1-b*x*x-(k*a*t-b*x*t)**2/(M-b*t*t)>F('.65')
def positive(A):
    while A:
        assert A[0][0]>0
        A=[[row[j]-row[0]*A[0][j]/A[0][0] for j in range(1,len(A))] for row in A[1:]]
for i in range(4):
    for j in range(4):
        x,y=F(3+2*i,10),F(3+2*j,10)
        u,h=(x+y)/2,(x-y)/2
        c=k*a*t
        m=M-k/100
        positive([[1+k*a*a-F('1.05'),0,c+a*k*u,a*k*h],
                  [0,1-b*a*a-F('.70'),-a*b*h,c-a*b*u],
                  [c+a*k*u,-a*b*h,m+k*u*u-b*h*h,(k-b)*u*h],
                  [a*k*h,c-a*b*u,(k-b)*u*h,m+k*h*h-b*u*u]])
print("Global and restricted quadratic inequalities verified.")

def W(delta,x,ell=0):
    x=I(x)
    v=x-t
    y=g+delta*v
    E=exp(I('-.25153594')-g*v-I(delta)*v*v/2+ell)/2
    return log(Phi(x)+E), phi(x)-y*E
def maximum(delta,ell,lo,hi,value):
    lo,hi=F(lo),F(hi)
    assert W(delta,lo,ell)[1]>0>W(delta,hi,ell)[1]
    assert W(delta,I(lo,hi),ell)[0]<F(value)
for D in [F('.65'),F('1.05')]:
    L=g-D*t
    if D<1:
        assert L*L<4*(1-D)*D*D
    else:
        assert L+(D-1)*F('.9')<D/(L+D*F('.9'))
    maximum(D,0,'.5763620','.5763623','.101309')
    if D<1:
        for x in ['.30','.89']:
            assert W(D,F(x))[0]+F('.101309')<F('.19785')
    else:
        for x in ['.45','.714']:
            assert 2*W(D,F(x))[0]<F('.19785')
        maximum(D,F('-.1'),'.6964820','.6964824','.069037')
        maximum(D,F('.1'),'.4761301','.4761306','.139192')
for j in range(4,10):
    x=F(j,10)
    R=phi(x)/Phi(x)
    assert R*(x-F('.1')+R)>F('.36')
gap=2*F('.101309')-F('.19785')
assert 10*(F('.19785')/2-F('.069037'))>F('.298')
assert 10*(F('.139192')-F('.19785')/2)<F('.403')
assert gap<(F('.36')+F('.34')*F('.298'))*F('.102')**2
print("Stationary superlevel: .298 < P < .403, .45 < mean tie < .714, |half difference| < .102.")
print("Projection and entropy loss sum <",gap)

# Residual cutoffs. Anchor at -9/20 from dual_intervals.txt, rounded out for this check.
s=I('.75689','.75690')
t=I('.48312','.48313')
v=I('.76304','.76305')
lam=I('.16978','.16979')
chi=I('.52413','.52414')
eta=I('-.03466','-.03465')
theta=F('-.45')*chi
p=lam*(1+s*s-t*t)-theta*(chi+2*eta)
L=sqrt(lam+theta*theta)
assert s<F('.757') and t*sqrt(lam)<F('.20') and F('.763')<v<F('.764')
assert -theta<F('.236') and F('.474')<L<F('.475') and sqrt(p)/L>F('1.21')
assert F('.763')/F('.816')>F('.93')
# Unconditional Gaussian marginals and the threshold on the stationary m.
J=lambda y:Phi(y)/phi(y)
prev=F(0)
total=F(0)
for row in [('0.85','.36','.05','.43'),('.6','.31','.10','.32'),('.4','.265','.15','.20'),
            ('.32','.22','.18','.12'),('.2','.22','.22','.065')]:
    c,h,massive,rem=map(F,row)
    B=F('.764')+c
    A=-(h+F('.236')*B)/F('.474')
    m=F('1.21')*(1+A*J(A))/(F('.475')*(F('1.21')*J(A)+J(B)))
    assert m>massive
    assert Phi(c/F('.757'))+Phi(h/F('.20'))-1-F('.403')>rem
    total+=rem*(massive**2-prev**2)
    prev=massive
assert total==F('.008203')
assert total*F('.93')**2/F('.757')**2>F('.012')
# Small-value estimates and Fano.
z=I(l-F('1e-10'),l+F('1e-10'))
nu=d/sqrt(z)
assert sqrt(z)*phi(nu)/Phi(nu)<1
assert sqrt(I('.403'))<F('.64') and Z/Phi(F('.348'))<F('.64')
assert (exp(I(2))-1)/2<F('3.2') and (exp(I('.5'))-1)*2<F('1.3')
e=2*gap+F('.403')*F('.64')*F('.008')*F('3.2')+F('.702')*F('.64')*F('.015')*F('1.3')
e+=F(4,4000**2)*(1/F('.008')**2+6/F('.015')**2)
assert e<F('.036')
assert exp(I('1.36'))**3 > F(2)/F('.036')
assert F('.036')*(1+3*F('1.36'))<F('.19785')
print("Both full residuals >1/4000 and both projected square residuals >.012.")
