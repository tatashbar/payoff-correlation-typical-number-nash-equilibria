"""Rational certificate for the total count upper bound at common payoffs.
No non-rational calculations enter a comparison. Standard library only.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

def ck(condition):
    if not condition:
        raise ArithmeticError('certificate failed')

# Outward projection to a common dyadic grid to keep denominators small.
S=2**36
def dn(x): return F((x*S)//1,S)
def up(x): return -dn(-x)

def log0(x):
    ck(1<=x<=2)
    z=(x-1)/(x+1)
    sm=2*sum(z**(2*i+1)/(2*i+1) for i in range(12))
    err=2*z**25/(25*(1-z*z))
    return dn(sm),up(sm+err)
l2,h2=log0(F(2))
@lru_cache(None)
def lg(x):
    ck(x>0)
    k=0
    while x<1:
        x*=2;k-=1
    while x>2:
        x/=2;k+=1
    l,h=log0(x)
    return l+min(k*l2,k*h2),h+max(k*l2,k*h2)

def atan(x):
    terms=[(-1)**i*x**(2*i+1)/(2*i+1) for i in range(15)]
    return sum(terms[:-1]),sum(terms)
ll,lh=atan(F(1,5));rl,rh=atan(F(1,239))
pl,ph=16*ll-4*rh,16*lh-4*rl
def root(x):
    v=isqrt(x.numerator*S*S//x.denominator)
    return F(v,S),F(v+1,S)
zl=root(1/(2*ph))[0]; zh=root(1/(2*pl))[1]
# For t>=0 return log Phi(t) and M(t)=phi(t)/Phi(t) in directed bounds.
@lru_cache(None)
def normal(t):
    ck(0<=t<=3)
    e=[F(1)]
    for i in range(1,34):e.append(-e[-1]*t*t/(2*i))
    # Taylor remainder has the sign of the next term for e^(-x), x>=0
    el,eh=dn(sum(e)),up(sum(e[:-1]))
    ck(el>0)
    v=[t*x/(2*i+1) for i,x in enumerate(e)]
    l=dn(F(1,2)+zl*sum(v)); h=up(F(1,2)+zh*sum(v[:-1]))
    return lg(l)[0],lg(h)[1],dn(zl*el/h),up(zh*eh/l)

# Global lower affine supports to the positive-sphere cost.
planes=[]
for i in range(129):
    v=F(i,64)
    L,H,M,N=normal(v)
    a=1+v*(v+M); b=1+v*(v+N)
    slope=dn(v*root(a)[0])
    offset=dn((1-b-v*v)/2-h2-H+lg(a)[0]/2)
    planes.append((slope,offset))
@lru_cache(None)
def plane(a):
    return max(planes,key=lambda z:z[0]*a+z[1])

@lru_cache(None)
def lower_m(p,t):
    return p*t-(1-p)*normal(t)[3]
@lru_cache(None)
def upper_m(p,t):
    return p*t-(1-p)*normal(t)[2]
w=F(3,100); d0=1-2*w
base=-w-lg(d0)[0]/2
def d(x): return d0+2*w*x

def bound(box):
    p0,p1,a0,a1,t0,t1=box
    p=(p0+p1)/2; a=(a0+a1)/2; t=min((t0+t1)/2,2*t0)
    h,c=plane(a)
    L,R,m,n=normal(t)
    best=-10
    for u in (t0,t1):
        tc=2*t*u-t*t
        ck(tc>=0)
        score=R+max(m*(u-t),n*(u-t))
        cost=min(c+h*b+tc*(1-b*b/2)/2 for b in (a0,a1))
        for q in (p0,p1):
            # tangent majorant of H(p)
            entropy=-q*lg(p)[0]-(1-q)*lg(1-p)[0]
            best=max(best,2*(entropy-q*(l2+cost)+(1-q)*score))
    M0=lower_m(p0,t0); M1=upper_m(p1,t1)
    x=p0*a0*a0; v=2*w*x/d0
    return (best+base-p0*(v-v*v/2)/2 + w*max(M0*M0,M1*M1)/d(p0)
       + w*p1/d(p1)*t1*max(0,M1) - w*x*x*t0*t0/d(x))

# For t>=3, use m^2 <= p^2*t^2+0.64 and discard all negative tilt terms.
# U <= 2 H(p)-2p log 2 - (1/2-2*w/d0)*9*p +base + 0.64*w/d0.
# Maximize its affine entropy majorant through p=1/16.
def tail(p):
    return (2*(-p*lg(F(1,16))[0]-(1-p)*lg(F(15,16))[0]-p*l2)
            -(F(1,2)-2*w/d0)*9*p+base+F(64,100)*w/d0)
# choose tangent p = 1/16 if the two endpoint checks pass
ck(max(tail(0),tail(1))<F(3608,10000))
print('PASS tangent upper for t >= 3')
limit=F(3608,10000)
stack=[(F(0),F(1),F(0),F(1),F(0),F(3))]
leaves=0; worst=F(-100)
while stack:
    box=stack.pop()
    val=bound(box)
    if val<limit:
        worst=max(worst,val)
        leaves+=1
        continue
    p0,p1,a0,a1,t0,t1=box
    i=max((0,2,4),key=lambda i:(box[i+1]-box[i])*(4,5,1)[i//2])
    x=(box[i]+box[i+1])/2
    ck(box[i+1]-box[i]>F(1,2**18))
    stack.append(box[:i]+(x,)+box[i+1:])
    stack.append(box[:i+1]+(x,)+box[i+2:])
print('PASS boxes',leaves,'maximum < 3608/10000, ceiling times 10^9:', -((-worst*10**9)//1))
print('PASS total mixed and pure count upper at common payoffs')
p=F(3,10); v=F(9,25); t=F(1)
lv,hv,ml,mh=normal(v)
R=1+v*(v+mh)
Iup=(R-1-v*v)/2-l2-lv+lg(R)[1]/2
a2lo=(v+ml)**2/R
trial=2*(-p*lg(p)[1]-(1-p)*lg(1-p)[1]-p*h2+(1-p)*normal(t)[0]-p*Iup)-p*(1-a2lo/2)*t*t
ck(trial>F('0.3615'))
print('PASS untilted mean exponent > 0.3615, floor times 10^9:',(trial*10**9)//1)
