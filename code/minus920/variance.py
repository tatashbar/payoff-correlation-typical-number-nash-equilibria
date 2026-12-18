"""Certify conditional T variance envelopes. Python 3 standard library only."""
from fractions import Fraction as Q
from functools import lru_cache
import math
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")
S = 10**90

def arct(n):
    terms = [Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(100)]
    return sum(terms),sum(terms[:-1])
ll,lh=arct(5)
rl,rh=arct(239)
J0=math.isqrt(int(S*S*(8*ll-2*rh)))
assert J0+1>math.isqrt(int(S*S*(8*lh-2*rl)))
L,H=Q(2012,1000),Q(2014,1000)
U,V=Q(245,100),Q(246,100)
N=512

@lru_cache(None)
def cell(i):
    """Enclose J(i/N) by propagation of integer endpoints."""
    assert abs(i)<=10*N
    al,ah=J0,J0+1
    bl,bh=divmod(S*abs(i),N)[0],(S*abs(i)+N-1)//N
    lo=hi=0
    for j in range(401):
        lo+=al+(bl if i>=0 else -bh)
        hi+=ah+(bh if i>=0 else -bl)
        A=N*N*(2*j+2)
        B=N*N*(2*j+3)
        al,ah=al*i*i//A,(ah*i*i+A-1)//A
        bl,bh=bl*i*i//B,(bh*i*i+B-1)//B
    # remaining absolute ratios at most 1/2
    e=2*(ah+bh)
    assert lo>e
    return Q(lo-e,S),Q(hi+e,S)

def branch(l,h):
    i,j=math.floor(l*N),math.ceil(h*N)
    xl,xh=Q(i,N),Q(j,N)
    jl,jh=cell(i)[0],cell(j)[1]
    # m(x)=x+1/J(x) is increasing, V=1-m(x)/J(x)
    ml=xl+1/cell(i)[1]
    mh=xh+1/cell(j)[0]
    assert ml>0
    return jl,jh,mh,1-ml/jh

def good(b,c,d,e):
    l,h=b+d,c+e
    jl,jh,m,v=branch(l/(L if l<0 else H),h/(H if h<0 else L))
    kl,kh,n,w=branch(-c,-b)
    pl=U*jl/(U*jl+H*kh)
    ph=V*jh/(V*jh+L*kl)
    pivot=max(pl,min(ph,Q(1,2)))
    bound=max(t*v/L**2+(1-t)*w for t in [pl,ph])+pivot*(1-pivot)*(m/L+n)**2
    return bound<=Q(6,5)+max(d,-e,0)**2/Q(10)

def check(b,c,d,e,depth=0):
    if good(b,c,d,e): return 1,depth
    assert depth<30,(b,c,d,e)
    if c-b>e-d:
        s=(b+c)/2
        n,k=check(b,s,d,e,depth+1)
        m,j=check(s,c,d,e,depth+1)
    else:
        s=(d+e)/2
        n,k=check(b,c,d,s,depth+1)
        m,j=check(b,c,s,e,depth+1)
    return n+m,max(k,j)

if __name__=='__main__':
    print("Closed boxes, maximum depth:",check(Q(-10),Q(10),Q(-6),Q(6)))
    print("PASS: variance <= 6/5 + beta^2/10 on the rectangle")
