"""Exact rational upper bound on the annealed rate, using the symmetry theorem."""
from fractions import Fraction as F
from math import factorial

def check(x):
    if not x:
        raise ArithmeticError('rational test failed')

def atan(x):
    s=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(15))
    return s-x**31/31,s

al,ah=atan(F(1,5))
bl,bh=atan(F(1,239))
pil,pih=16*al-4*bh,16*ah-4*bl
b=F('0.79788456080286')
B=F('0.79788456080287')
check(b*b*pih<2<B*B*pil)

def expbound(x,high):
    check(abs(x)<1)
    m=14 if high else 13
    total=sum(x**i/factorial(i) for i in range(m+1))
    return total+(2*x**15/factorial(15) if x>0 and high else 0)

def phiHi(x):
    check(0<=x<=1)
    return (1+B*sum((-1)**k*x**(2*k+1)/(2**k*factorial(k)*(2*k+1)) for k in range(11)))/2

def certificate(rho,goal,N):
    D=rho/(1-rho)
    def delta(t):return b*b*D*t*t/(2+D*t*t)
    check(B*expbound(delta(F(1)),True)<1)
    cap=expbound(goal/2,False)
    largest=F(0)
    for i in range(N):
        l,u=F(i,N),F(i+1,N)
        d=delta(l)
        # Maximum on the cell is the clipped b0 exp(d). Final interval extends to infinity.
        lo=min(u,max(l,b*expbound(d,False)))
        hi=min(u,max(l,B*expbound(d,True)))
        val=phiHi(hi)+expbound(-lo*lo/2-d,True)/2
        largest=max(largest,val)
    print('r =',-rho,'cells =',N,'target =',goal,'minimum rational slack (rounded below) =',int((cap-largest)*10**12),'* 10^(-12)')
    check(largest<cap)

certificate(F('.035'),F('.2772'),200)
certificate(F('.04'),F('.277'),200)
certificate(F(0),F('.282'),1)
check(5*F('.63')**2*pil/2>F('3.1'))
check(expbound(F('.565'),True)**2<F('3.1'))
check(F('.282')-F('.26')*F('1.13')<F('-.01'))
print('PASS: mean bounds and obstruction, using exact rational arithmetic')


# Independent tangent argument, conditional only on the analytic concavity result.
def phiLo(x):
    return (1+b*sum((-1)**k*x**(2*k+1)/(2**k*factorial(k)*(2*k+1)) for k in range(12)))/2

Vlo=phiLo(b)+expbound(-B*B/2,False)/2
Vhi=phiHi(B)+expbound(-b*b/2,True)/2
pmin=expbound(-B*B/2,False)/(2*Vhi)
pmax=expbound(-b*b/2,True)/(2*Vlo)
check(Vhi<expbound(F('.28164439')/2,False) and Vlo>expbound(F('.28164438')/2,True))
check(pmin>F('.31591589') and pmax<F('.31591590'))
check(pmin*b**4>F('.12803588') and pmax*B**4<F('.12803590'))
check(F('.28164439')-F('.03434')*F('.12803588')<F('.277248'))
check(F('.28164439')-F('.035')*F('.12803588')<F('.277164'))
# Lower bound on minus the curvature of the mean exponent.
value=pmin*b**4*(2-4*B**2*(1-b*b)+b**4*(1+pmin-B*B)/2)
check(value>F('.15521'))
print('PASS: tangent upper bounds at -0.03434 and -0.035, gap curvature at zero')
