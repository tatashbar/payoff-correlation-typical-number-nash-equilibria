"""Exact symbolic checks for the mean-count optimization. Requires SymPy."""
from sympy import symbols, factor, diff, sqrt

def check(e, label):
    if factor(e) != 0:
        raise ArithmeticError(label)
    print('PASS', label)

r, q, z, L, K, m, u = symbols('rho q z L K m u')
check((K+r*q)*(L+r*z)-r**2*(1+L*q)*(1+K*z)
      -(K*L-r)*(1-r*q*z)-r*(1-r)*(1+L*q)*(1+K*z),
      'two-threshold slope comparison')
a, A, M, l = symbols('a A M ell', positive=True)
J = a**2+(l-1)*(1-a**2)
ell_v = sqrt(l)*J/a
a_v = sqrt(l)*(1-a**2) - a*ell_v/(2*l)
check(ell_v/a_v - 2*l*J/(a*(l+1-(l+2)*a**2)), 'direction derivative')
h = 1-L
Q = h+L*a**2
d = a**2/Q
m = h*d
t = m/a
ma = diff(m,a)
check(ma-2*t**2/a,'partial aligned-score derivative')
B = A+L*ma
da = (L*d**2-m)/B
dm = diff(m,L)+ma*da
dt = diff(t,L)+diff(t,a)*da
W = h**2/a**2+L**2
check(B*dm + A*d**2 + ma*m,'total aligned-score derivative')
check(B*dt + (A+t*W)*d**2/a,'threshold derivative')
check(-B*((2*M+2*t+L*a)*dt+m-L*t*da)
      -A*d**2/a*(2*M+2*t+L*a-h*Q/a)
      -2*t*d**2*((M+t)/a*W+L*(L**2-h**2/a**2)), 'support derivative')
check(t/a*W-L*h**2/a**2-h*(h**3+a**2*L**3)/(a**2*Q), 'positivity identity')
check(diff(t+L*a/2-h*Q/(2*a),L)-(Q/a-a**3/Q**2), 'threshold comparison')
