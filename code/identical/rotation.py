"""Finite diagnostics for the common-payoff map and the scalar window obstruction.
Requires SymPy. These examples do not prove a probabilistic asymptotic bound.
"""
from sympy import Matrix, Rational, eye, ones, zeros, kronecker_product
from fractions import Fraction
if not __debug__:
    raise RuntimeError("Enable Python assertion checks")

def verify_rotation():
    count=0
    H=Matrix([[1,1],[1,-1]])
    R=kronecker_product(H,H)/2
    for k in (4,16):
        if k==16:
            R=kronecker_product(R,R)
        e=ones(k,1)
        assert R.T*R==eye(k) and R[:,0]==e/Rational(k**.5)
        for j in range(1,7):
            x=ones(k,1)
            x[0]=k**j
            x=x/sum(x)
            y=Matrix([j+1+l for l in range(k)])
            y=y/sum(y)
            W=Matrix.diag(*range(2,2+k))
            v=Rational(j-3,7)
            G=(eye(k)-e*x.T)*W*(eye(k)-y*e.T)+v*e*e.T
            assert G*y==v*e and G.T*x==v*e
            M=R*G+(e-R*e)*v*e.T
            x1=R*x
            assert min(x1)>0
            x1=x1/sum(x1)
            assert M*y==v*e and M.T*x1==v*e
            P=eye(k)-e*e.T/k
            assert (P*M*P).rank()==k-1
            # Shift in normalized row coordinates before versus after rotation.
            assert R.T*M==G+(R.T*e-e)*v*e.T
            assert (P*M*P-P*R*G*P)==zeros(k,k)
            count+=1
    print("PASS %d exact common-payoff rotations, shifts and contrast ranks"%count)

def window_example():
    # Y_{2^j} is a fair bit. Between such sizes use a deterministic descent.
    # Pairwise negative steps are bounded, yet this scalar process has spikes.
    # This checks a logical limitation, not a game construction.
    def values(n):
        b=1<<(n.bit_length()-1)
        if n==b:
            return [Fraction(0),Fraction(1)]
        return [1-Fraction(n-b-1,b-1)]
    for n in range(2,65536):
        assert max(values(n))-min(values(n+1))<=Fraction(3,n)
    print("PASS scalar sparse-exception check through dimension 65536")
if __name__=="__main__":
    verify_rotation()
    window_example()
