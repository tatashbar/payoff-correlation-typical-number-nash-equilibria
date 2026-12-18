"""Independent exact evaluation of both forms of the pair gain in the four-variable lower test at r = -9/20.
The common log terms are omitted. Test data need not be feasible couplings.
"""
from fractions import Fraction as Q
from random import Random
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")
rng=Random(20261217)

def mat(a,b,c,d):
    return [[a,b],[c,d]]
def mul(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def transpose(A):
    return list(zip(*A))
def dot(A,B):
    return sum(a*b for aa,bb in zip(A,B) for a,b in zip(aa,bb))
def inv(a):
    return mat(1/(1-a*a),-a/(1-a*a),-a/(1-a*a),1/(1-a*a))
def trial(r,u,t,z,w,chi,V):
    k=-r*chi
    c=chi-k
    v=V-2*k*chi+k*k
    M=[mat(c,z[i]+w[i]-k*u[i],z[i]-w[i]-k*u[i],c) for i in (0,1)]
    P=[mul(mul(inv(u[i]),M[i]),inv(u[1-i])) for i in (0,1)]
    old=sum((u[1-i]*(t[i]-2*k*z[i]+k*k*u[i])-u[1-i]**2*v)/(1-u[1-i]**2)
            for i in (0,1))
    old+=(r*dot(P[0],transpose(M[1]))-r*r*sum(dot(P[i],M[i]) for i in (0,1))/2)/(1-r*r)
    old-=2*r*c*c/(1+r)
    a,b=u
    x,y=z[0]-chi*b,z[1]-chi*a
    g,h=w
    positive=-r/(1-r)
    negative=-r/(1+r)
    new=sum((u[1-i]*t[i]-u[1-i]**2*V)/(1-u[1-i]**2) for i in (0,1))
    new+=((1+a*b)*(positive*(x-y)**2-negative*(x+y)**2)+
          (1-a*b)*(positive*(g+h)**2-negative*(g-h)**2))/(2*(1-a*a)*(1-b*b))
    assert old==new
def draw():
    return Q(rng.randrange(-92,93),93)
cases=0
for r in (Q(-9,20),Q(-1,10),Q(-7,8)):
    for _ in range(128):
        trial(r,*[[draw(),draw()] for j in range(4)],draw(),draw())
        cases+=1
print("PASS",cases,"asymmetric rational cross-moment identities")

