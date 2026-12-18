"""Exact tests of the common-payoff row rotations in Q(sqrt(m/(m+2))).

These are finite unit tests. Unbounded m and the probabilistic argument
are covered by the paper's proof. No third-party packages are required.
"""
from fractions import Fraction as F
from itertools import product
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")


class Radical:
    """a + b sqrt(r), for a single r=m/(m+2) at a time."""
    r = None

    def __init__(self, a=0, b=0):
        self.a, self.b = F(a), F(b)

    def __add__(self, other):
        if not isinstance(other, Radical):
            other = Radical(other)
        return Radical(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Radical(-self.a, -self.b)

    def __mul__(self, other):
        if not isinstance(other, Radical):
            other = Radical(other)
        return Radical(self.a * other.a + self.r * self.b * other.b,
                       self.a * other.b + self.b * other.a)

    __rmul__ = __mul__

    def sign(self):
        a, b = self.a, self.b
        if a < 0:
            return -(-self).sign()
        if b >= 0:
            return int(a > 0 or b > 0)
        diff = a*a - self.r*b*b
        return int(diff > 0) - int(diff < 0)


def rotate(a, j, d, avg, m, cosine, sine):
    """Compute three coordinates and the common donor displacement."""
    u = a - (j + m*avg)/(m+1)
    t = j - avg
    x = Radical((cosine-1) * F(m+1,m+2) * u, -sine * t)
    y = Radical((cosine-1) * F(m,m+1) * t, sine * u)
    dy = y + (-x) * F(1,m+1)
    dd = (-x) * F(1,m+1) + (-y) * F(1,m)
    return x+a, dy+j, dd+d, dd


def check():
    l, lmax = F(1), F(3)
    t = F(1,160)
    cosine, sine = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    # beta=2 atan(t)<2t. Use an extra donor if rounding requires it.
    assert cosine*cosine + sine*sine == 1
    cases = 0
    for B in map(F,(32,128,1024,2048)):
        m = 1 + int(16*t*B/l) + 1
        Radical.r = F(m,m+2)
        for a,j,d,others in product((l/10**8,l/2,l,lmax,B/2,B),
                                    (l,lmax), (l,lmax), (l,lmax)):
            if a >= l/2 and j < max(d,others):
                continue
            avg = (d+(m-1)*others)/m
            sign = -1 if a < l/2 and j > avg else 1
            x,y,z,delta = rotate(a,j,d,avg,m,cosine,sign*sine)
            w = others + delta
            for coord in (x,y,z,w):
                assert coord.sign() > 0 and (B+(-coord)).sign() >= 0
            assert (x+y+z+(m-1)*w+(-a-j-m*avg)).sign() == 0
            old2 = a*a + j*j + d*d + (m-1)*others*others
            assert (x*x+y*y+z*z+(m-1)*w*w+(-old2)).sign() == 0
            cases += 1
    print(f"PASS  {cases} exact donor rotations, positivity, cap, sum and squared norm")


if __name__ == "__main__":
    check()
