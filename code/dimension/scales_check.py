"""Finite exact unit checks for the dimension comparison argument.

No random samples or external inputs. These identities are finite checks only.
Run using Python 3.10 or newer: python3 scales_check.py
"""
from fractions import Fraction as F
from itertools import product
from math import comb
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")


def stopped_sum(steps=9):
    """Exhaust the finite tree, with first hits of high and low values."""
    def a(n):
        return F((7*n + 11) % 23, 23)
    p = [F(1, k+2) for k in range(steps)]
    normalization = expected_gap = expected_sum = F()
    for flips in product((0,1), repeat=steps):
        prob = F(1)
        T = [1]
        for k, xi in enumerate(flips):
            prob *= p[k] if xi else (1-p[k])
            T.append(T[-1]*(2+xi))
        tau = next((i for i in range(1,5) if a(T[i]) >= F(2,3)), 4)
        sigma = next((i for i in range(5,steps) if a(T[i]) <= F(1,3)), steps)
        normalization += prob
        expected_gap += prob * (a(T[tau]) - a(T[sigma]))
        expected_sum += prob * sum(
            a(T[k])-(1-p[k])*a(2*T[k])-p[k]*a(3*T[k])
            for k in range(tau,sigma)
        )
    assert normalization == 1
    assert expected_sum == expected_gap != 0
    print(f"PASS  {2**steps} paths, expected sum = stopped gap = {expected_gap}")


def deletion():
    """Retention probabilities >= (delta/2)^(2j), tested on a finite grid."""
    tests = 0
    for n in range(2,36):
        for size in range(1,n+1):
            unused = n-size
            for j in range(unused//2 + 1):
                retain = F(comb(unused,j),comb(n,j))**2
                assert retain >= F(unused,2*n)**(2*j)
                tests += 1
    print(f"PASS  {tests} exact deletion comparisons")


def floors():
    """Ensure floors differ by at most c-1 over exact rational meshes."""
    tests = 0
    for j in range(11):
        for c in (2,3):
            for t in range(513):
                x = F(512+t,512)
                q = 2**j*x
                assert 0 <= (c*q)//1-c*(q//1) <= c-1
                tests += 1
    print(f"PASS  {tests} exact floor comparisons")


if __name__ == "__main__":
    stopped_sum()
    deletion()
    floors()
