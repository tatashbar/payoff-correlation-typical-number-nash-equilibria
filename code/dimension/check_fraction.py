"""Small arithmetic diagnostics. No external modules."""
from fractions import Fraction as F
from math import exp, log
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")

def check_hierarchy(theta, depth):
    b = [theta + (1-theta)*F(j, depth) for j in range(depth)]
    # Products of conditional means in second derivative, levels 0 through depth.
    coeff = [F(0) for _ in range(depth + 1)]
    coeff[-1] = -1
    for j in range(depth):
        coeff[j+1] += b[j]
        coeff[j] -= b[j]
    coeff[0] += theta
    assert coeff[0] == 0
    assert all(x == -(1-theta)/depth for x in coeff[1:])
    assert all(b[j] >= F(j,depth) for j in range(depth))

def check_fraction(theta):
    b = 4
    for x in (1,2,4,12):
        for y in (4,8,16):
            for a in (0,0.1,0.5):
                law = ((x,a),(y,1-a))
                norm = sum(q*z**theta for z,q in law)
                assert norm + 1e-12 >= 0.5*b**theta
                tilted_low = sum(q*z**theta for z,q in law if z<b)/norm
                assert tilted_low <= 2*sum(q for z,q in law if z<b) + 1e-12
                if 1 < theta <= 1.5:
                    e1, e2 = [sum(q*(z+2)**j for z,q in law) for j in (1,2)]
                    lhs = sum(q*(z+2)*z**(theta-1) for z,q in law)/norm
                    rhs = (e1**(2-theta)*e2**(theta-1)/norm)**(1/theta)
                    assert lhs <= rhs + 1e-12
                for j in (1,2):
                    if theta>j:
                        continue
                    lhs = sum(q*(z+2)*z**(theta-j) for z,q in law if z>=b)/norm
                    rhs = 2*b**(-j)*sum(q*(z+2) for z,q in law)
                    assert lhs <= rhs + 1e-12

def check_secants():
    counts = [1,3,7,17]
    n = 4
    previous = 0
    for i in range(1,12):
        v = 2.0**(-i)
        secant = (log(sum(counts))-log(sum(x**(1-v) for x in counts)))/(n*v)
        tilted = -log(sum(x*exp(-v*log(x)) for x in counts)/sum(counts))/(n*v)
        assert abs(secant-tilted) < 1e-11 and previous <= secant
        previous = secant

def check_smoothing():
    for r in [F(-9,20),F(-999,1000),F(0),F(8,10),F(99,100)]:
        for j in range(2,16):
            v = F(1,2**j)
            s2 = 2*v
            if s2 >= 1-abs(r):
                continue
            r0 = r/(1-s2)
            assert abs(r0)<1 and v*(1+abs(r0))*(1-s2)<s2
            assert s2/(1-abs(r))<1
            assert s2 > v*(1+abs(r))/(1+v)

if __name__ == "__main__":
    for theta in (F(1,1000), F(1,4), F(1,2), F(999,1000)):
        for depth in (1,2,3,7,81):
            check_hierarchy(theta, depth)
        check_fraction(float(theta))
    for theta in (1,1.1,1.25,1.5):
        check_fraction(theta)
    check_secants()
    check_smoothing()
    print("PASS fractional checks: hierarchy weights, conditional tilt, secants, noise sandwich")
    print("Finite arithmetic diagnostics only. No conclusion about the unsmoothed low-power limit.")
