"""Outward bounds of truncated Gaussian moments. No special functions."""
from math import isqrt
from fractions import Fraction
from struct import pack
from pathlib import Path
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")
def series(j):
    t=[Fraction((-1)**a,(2*a+1)*j**(2*a+1)) for a in range(150)]
    return sum(t),sum(t[:-1])
S=10**150
N=2048
la,ua=series(5)
lb,ub=series(239)
C=isqrt(int(S*S*(8*la-2*ub)))
assert C+1>isqrt(int(S*S*(8*ua-2*lb)))
def ceildiv(x,y):
    return -((-x)//y)
def put(i,lo,hi):
    assert 0<lo<=hi and 10**16*(hi-lo)<lo
    stream.write(pack("d",(hi+lo)/(2*S)))
def one(i):
    a,b=C,C+1
    c,d=S*i//N,ceildiv(S*i,N)
    s=t=0
    for j in range(501):
        s+=a
        t+=b
        n,m=N*N*(2*j+2),N*N*(2*j+3)
        a,b=a*i*i//n,ceildiv(b*i*i,n)
        c1,d1=c*i*i//m,ceildiv(d*i*i,m)
        if i<0:
            s+=c;t+=d
        else:
            s+=c;t+=d
        c,d=c1,d1
    e=2*(b+max(abs(c),abs(d)))
    v,w=s-e,t+e
    put(i,v,w)
    l,h=S,S
    for k in range(8):
        x,y=min(i*v,i*w),max(i*v,i*w)
        L,H=x//N+max(1,k)*l,ceildiv(y,N)+max(1,k)*h
        l,h,v,w=v,w,L,H
        put(i,v,w)
with Path("moments.bin").open("wb") as stream:
    for i in range(-11*N,11*N+1):one(i)
print("Certified",22*N+1,"grid points, orders 0 to 8")
