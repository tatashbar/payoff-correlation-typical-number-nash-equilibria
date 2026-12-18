"""Exact algebra for the one-sided first variation. Run python edge_check.py.
Requires sympy. No nonlinear solver, integration grids or input files.
The expansion of the ray integrals is justified in the accompanying text.
"""
from sympy import Matrix, diag, eye, zeros, Rational as R, sqrt, pi, symbols, simplify, expand, Poly, factorial2

s = sqrt(2)
c = s / 2
d0 = pi * sqrt(3) / 2
rho = sqrt(pi / 2)
Z, X, G, t = symbols("Z X G t")
q, g, B = symbols("q g B")
col = list(eye(12).columnspace())
uc, uh, um, up, vc, vh, vm, vp, aa, ab, gg, jj = col

def sq(x, y=None):
    if y is None:
        y = x
    return (x*y.T + y*x.T)/2

def check(name, got, expected):
    diff = (got - expected).applyfunc(simplify)
    assert diff == zeros(*diff.shape), (name, diff)
    print(name, expected.tolist())

def form(e):
    r = t - 1
    A, F, U = Matrix.hstack(uc, uh), Matrix.hstack(vc, vh), Matrix.hstack(um, r*up)
    D = Matrix([[1, -d0*t], [-d0*t, 1]])
    Q = (1+t)*sq(jj) - sq(aa)/2 + e*sq(aa, gg) + A*D*A.T - U*D*U.T/2
    Q += e*(U*D*(F-c*A).T+(F-c*A)*D*U.T)
    K = [uc + (r-e)*c*um - e*r*vm, e*(uh-s*d0*t*um)+(e-1)*r*c*up-vp]
    if e == 1:
        K.append(ab-c*aa)
    else:
        Q += -r/(1-r)*sq(ab+c*aa)
    K = Matrix.hstack(*K).T
    return Q.subs(t, 0), K.subs(t, 0), Q.diff(t).subs(t, 0), K.diff(t).subs(t, 0)

def bulk(i):
    """Coefficients of G, G^2-1 in the bulk through order one."""
    fields = Matrix([Z, X+d0*t*Z, s*i*(Z+t*(Z-rho)), s*i*(X+t*(X-d0*Z))])
    d = i*s*(1+t)
    return Matrix.hstack(Matrix.vstack(fields*d,fields,zeros(4,1)), aa*d*d+ab*d+gg)

def normal(k):
    return 0 if k%2 else factorial2(k-1)

def integrate_bulk(expr, i):
    # Only powers Z^0,Z^1,Z^2 occur.
    half = [R(1,2), (2*i-1)/sqrt(2*pi), R(1,2)]
    return simplify(sum(v*half[z]*normal(x) for (z,x), v in Poly(expr,Z,X).terms()))

def bulk_first():
    result = zeros(12)
    for i in (0,1):
        T = bulk(i)
        F = T.subs(t,0)
        A = T.diff(t).subs(t,0)*diag(1,2)*F.T
        result += (A+A.T).applyfunc(lambda f: integrate_bulk(f,i))
        result += (1-2*i)*(F*diag(1,2)*F.T).subs(Z,0).applyfunc(lambda f: integrate_bulk(f,i))
    return result

def integrate_X(expr):
    return simplify(sum(v*normal(k) for (k,),v in Poly(expand(expr),X).terms()))

def layer():
    # Raw coordinates (1,G,G^2) times the active and inactive indicators.
    moments = [q,g,q+B*g,(2+B**2)*g,3*q+(B**3+3*B)*g]
    ca = Matrix(3,3,lambda i,j:moments[i+j])
    ci = Matrix(3,3,lambda i,j:normal(i+j))-ca
    C = diag(ca,ci)-sq(Matrix([q,g,q+B*g,1-q,-g,1-q-B*g]))
    J, GJ, G2J, inactive, GI, G2I = eye(6).columnspace()
    Gv = GJ+GI
    U = g-B*q
    W = GJ-B*J
    d, d2, da = s*W, 2*(G2J-2*B*GJ+B*B*J-2*U*W), s*(G2J-B*GJ-U*Gv)
    fields = Matrix([0,X,0,s*X*q+2*g/sqrt(3)])
    T = Matrix.vstack(fields*d.T,fields*Gv.T,d2.T,da.T,(G2J+G2I).T,J.T)
    return C,T

def verify():
    Rb = bulk_first()
    C,T = layer()
    U = g-B*q
    integrands = [q*(1-q), U*(U+B), g*(2*U+B)]
    integrals = Matrix([R(3,4),R(1,2),R(3,2)])
    for e in [1,-1]:
        print("class",e)
        Q,K,Q1,K1 = form(e)
        bulk0 = [bulk(i).subs(t,0) for i in [1,0]]
        B0 = Matrix.hstack(*[A[:,0].diff(x)/s for x in [Z,X] for A in bulk0],
                           *[A[:,1] for A in bulk0])
        S = Matrix([[0,1],[1,0]])
        check("bulk test", B0.T*Q*B0, diag(e*S,-e*S,e*S))
        check("bulk constraints", K*B0, zeros(K.rows,6))
        P = B0*diag(*[Matrix([1,v])/s for v in [e,-e,e]])
        L = Q*P
        check("normalization",L.T*P,eye(3))
        check("regular", P.T*Q1*P, diag(0,0,0 if e>0 else -1))
        check("bulk derivative", L.T*Rb*L, diag(1-e,1+e,1-e))
        check("bulk rows", K1*P+K*Rb*L, diag((1-2*e)*c,0,-1)[:K.rows,:])
        first = (K*Rb*K.T)[0,:]
        check("W bulk correction", first, zeros(1,K.rows))
        A = L.T*T
        W = K*T
        check("W layer first row", W[0,:], zeros(1,6))
        for i in [0,1]:
            H = L.T*bulk0[i].subs(Z,0)
            check("bulk covariance at cut", (H*diag(1,2)*H.T).applyfunc(integrate_X), diag(0,1,1))
        layerQ = (A*C*A.T).applyfunc(integrate_X)-diag(0,1,1)
        layerK = W*C*A.T
        # Integrate using only three scalar identities from the paper.
        if e>0:
            cq = Matrix([0,-4,0]).T
            ck = Matrix([2*s,-2*s,0]).T
            check("layer k3 integrand", layerK[2,:].applyfunc(integrate_X), Matrix([[0,0,integrands[2]]]))
        else:
            cq = Matrix([2,-2,-2]).T
            ck = Matrix([-2*s,0,0]).T
        Qint, Kint = (cq*Matrix(integrands))[0], (ck*Matrix(integrands))[0]
        check("layer covariance integrand", layerQ, diag(0,Qint,0) if e>0 else diag(0,0,Qint))
        check("layer k2 integrand",layerK[1,:2].applyfunc(integrate_X), Matrix([[0,Kint]]))
        check("integrated coefficients", Matrix.vstack(cq,ck)*integrals,
              Matrix([-2,c]) if e>0 else Matrix([R(-5,2),-3*c]))
    print("All exact identities verified.")

if __name__=="__main__":
    verify()
