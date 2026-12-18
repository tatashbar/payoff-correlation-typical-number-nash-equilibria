"""Exact polynomial checks independent of the endpoint quadrature. Run without -O."""
from sympy import symbols, Rational as R, cancel, diff, simplify, sqrt, pi, Matrix
if not __debug__:
    raise RuntimeError("Run without -O")

def zero(title, expr):
    assert simplify(cancel(expr)) == 0, title
    print("PASS", title)

r, k, b1, b2, c1, c2, d1, d2 = symbols("rho k b1 b2 c1 c2 d1 d2", positive=True)
P = k**2
p0 = P/r
q = p0-P
d = -(d1-d2)/(2*(P+p0))
# Diagonal identity after substitution c^2 = 1+d^2.
c = symbols("c")
diag = (2*P*d*d+c*(d1+d2)+d*(d1-d2)-q
        -(d1+d2)**2/(4*q)+(d1-d2)**2/(4*(P+p0)))
zero("reciprocal diagonal innovation cost",
     diag+(d1+d2-2*q*c)**2/(4*q)-q*(c*c-1-d*d))
psi = lambda u,v: (-r*u*v-r*r*(u*u+v*v)/2)/(1-r*r)
zero("asymmetric crossed terms", sum(psi(a,b)-a*a/2+(a+r*b)**2/(2*(1-r*r))
                                      for a,b in [(b1,c2),(b2,c1)]))
# Original gain for a support-restricted stationary law.
chi, mu, eta, lam, s2 = symbols("chi mu eta lambda q")
th = -r*chi
p = lam*(1+s2)-mu-2*th*eta-th*chi
z = (1-r)*chi
Y2 = 1-lam+2*th*chi+th*th
cost = -Y2+(1-lam+mu)-2*(mu+th*eta)+lam*(1+s2)-r*z*z/(1-r)-p
zero("ray exponent, independent of the tilt prefactor", cost)
for x in (chi,mu,eta,lam,s2):
    zero("gradient in "+str(x),diff(p,x)-(1+s2)*diff(lam,x)
         +2*(eta+chi)*diff(th,x)-lam*diff(s2,x)-2*r*chi*diff(eta,x)+diff(mu,x))
u, b, C, L, N, H = symbols("u b C Lambda N H")
h = sqrt(pi/2)
phi = 1/sqrt(2*pi)
kap = phi/(u*sqrt(pi))
V = Matrix([1-4*kap/3,u*u*(h*h-1-2*sqrt(2)*C-4*phi*b),
            -2*C-sqrt(2)*phi*b, 2*H-sqrt(2)*L*u*u, phi*(1/u-2*L*u+sqrt(2)*H/u),
            N*(1-2*kap)+kap/2])
u0 = 4/(3*sqrt(2)*pi)
sol = {u:u0,b:h*(h*h-1),C:-(h*h-1)/(2*sqrt(2)),L:1/u0**2,N:R(3,4),H:1/sqrt(2)}
for i,a in enumerate(V):
    zero("rescaled row "+str(i+1),a.subs(sol))
jac = simplify(V.jacobian([u,b,C,L,N,H]).det().subs(sol))
assert jac.is_zero is False
print("PASS limiting Jacobian determinant",jac)
w,x = symbols("w x")
S = R(3,4)*(w-w*w)
zero("support profile", S.subs(w,4*x/3)-x+4*x*x/3)
zero("square at support maximizer", x-4*x*x/3-R(3,16)+4*(x-R(3,8))**2/3)
zero("cubic coefficient",R(1,6)-R(1,4)+R(1,2)-pi/4+S.subs(w,R(1,2))-(R(29,48)-pi/4))
D = 1/sqrt(pi)-R(2,3)/(2*sqrt(pi))
assert simplify(2/pi-(2*D)**2).is_positive
print("PASS obstruction margin squared comparison",simplify(2/pi-(2*D)**2))

