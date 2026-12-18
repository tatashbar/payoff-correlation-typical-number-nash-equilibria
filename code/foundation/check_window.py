"""Check the determinant and critical-window identities in the zero-sum section.

Exact: combinatorial row interpolation, the polynomial sum in the ODE,
and the rational variance and row correlation after projection.
Numerical only: compare the integral from the two normal directions before
differentiation with the finite formula, and check the window formula against
its direct scaled integral. No Monte Carlo or input files.
"""
import math as math
from fractions import Fraction as Q
from scipy.integrate import quad
from scipy.special import betainc


def require(condition, note):
    if not condition:
        raise ArithmeticError(note)


def exact_checks():
    row_tests=0
    for ell in range(1, 65):
        for d in range(ell + 1):
            left=sum(Q(math.comb(d,j)*(j+1),math.comb(ell,j)) for j in range(d+1))
            right=Q((ell+1)*(ell+2),(ell-d+1)*(ell-d+2))
            require(left == right, ("row expansion",ell,d))
            row_tests += 1
    for m in range(2, 513):
        # (1-x)^2 sum_j (j+1)x^j [1+(1-x)(m-1-j)].
        p=[0]*(m+3)
        for j in range(m):
            p[j]+=(j+1)*(m-j)
            p[j+1]-=(j+1)*(m-1-j)
        for step in range(2):
            p=[x-(p[i-1] if i else 0) for i,x in enumerate(p)]
        q=[0]*len(p)
        q[0]=m
        q[1]=-m-1
        q[m+1]=1
        require(p==q, ("ODE polynomial",m))
    # Given projections on normals of cosine s, compute the remaining
    # row covariance by the two by two inverse Schur complement.
    schur=0
    for i in range(1,20):
        r=Q(i,20)
        for j in range(-19,20):
            s=Q(j,20)
            loss=r*r*(1-s*s)/(1-r*r*s*s)
            reduced_variance=1-loss
            reduced_cross=r*s-loss*r*s
            require(reduced_variance==(1-r*r)/(1-r*r*s*s),("variance",r,s))
            require(reduced_cross/reduced_variance==r*s,("correlation",r,s))
            schur+=1
    print("Exact PASS",row_tests,"row identities,",511,"ODE polynomials,",schur,"Schur checks")


def finite(m,r):
    a=math.exp(math.lgamma((m+1)/2)-math.lgamma(1+m/2))/math.sqrt(math.pi)
    return a*(1-r**(2*m))/math.sqrt(1-r*r)+r**m*betainc(m/2,0.5,r*r)


def from_two_normals(m,r):
    delta=1-r*r
    a=math.exp(math.lgamma((m+1)/2)-math.lgamma(1+m/2))/math.sqrt(math.pi)
    cm=math.exp(math.lgamma(m/2)-math.lgamma((m-1)/2))/math.sqrt(math.pi)
    def integrand(v):
        s=v/math.hypot(1,v)
        psi=math.sqrt(1-r*r*s*s)+r*s*math.asin(r*s)
        poly=sum((j+1)*r**(2*j)*(1-j*(1-s*s)/(m-1)) for j in range(m))
        w=math.exp(1.5*math.log1p(v*v)-(m+3)/2*math.log1p(delta*v*v))
        return w*psi*delta*delta*poly
    return 2*a*cm*quad(integrand,0,math.inf,epsabs=2e-12,epsrel=2e-12)[0]


def window(z):
    return math.exp(-z)*math.erfc(math.sqrt(z))-math.expm1(-2*z)/math.sqrt(math.pi*z)


def scaled_integral(z):
    # Limit with m(1-r) -> z in the normal integral, v = w/sqrt(z).
    j1,j2=[quad(lambda y:y**j*math.exp(-2*z*y),0,1,epsabs=1e-14)[0] for j in (1,2)]
    def integrand(w):
        v=w/math.sqrt(z)
        return math.exp(-w*w)*(1+v*math.atan(v))*((1+v*v)*j1-j2)
    return 8*z**1.5/math.pi*quad(integrand,0,math.inf,epsabs=2e-13,epsrel=2e-13)[0]


if __name__=="__main__":
    exact_checks()
    errors=[abs(finite(m,r)-from_two_normals(m,r))
            for m in (2,3,4,6,10,30,75) for r in (0,.1,.4,.7,.9,.97,.999)]
    require(max(errors)<1e-9,"finite formula quadrature")
    print("Numerical PASS",len(errors),"finite comparisons within 1e-9")
    print("z    limit of E N    D(z)")
    for z in (.001,.01,.1,.25,.5,1,2,4,8):
        d=window(z)
        require(abs(d-scaled_integral(z))<1e-9,"window quadrature")
        print(f"{z:.3f} {math.exp(z)*d:.9f} {d:.9f}")
    print("Numerical PASS 9 window comparisons within 1e-9")
