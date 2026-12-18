"""Independent checks of the hard-projection covariance and determinant.

The cancellation is symbolic. The numerical checks compare the quadratic
score difference to a direct Gaussian inversion with independent synthetic
Gram data in four dimensions. The order-n log-Jacobian term is omitted
on both sides, as are the finitely many determinant corrections.
"""
import numpy as np
import sympy as sp


def cancellation():
    # S0 uses averages of the conditional products in (X,R) coordinates.
    a, h, b, g, f, d, v, x, r, s = sp.symbols("a h b g f d v x r s")
    S0 = sp.Matrix([[a,h,b], [h,(g+b)/2,f], [b,f,d]])
    u = sp.Matrix([x*s,-1,0])
    H = sp.Matrix([[(1-2*v)*s**2,0,s], [0,0,0], [s,0,0]]) + 2*r*s/(1+r*s)*u*u.T
    S1 = sp.Matrix([[a,h,b], [h,(g-1+b)/2,f-x], [b,f-x,d+1-2*v]])
    J = sp.Matrix([[0,0,1], [0,2*r,0], [1,0,0]])
    I = sp.eye(3)
    assert sp.factor((1+r*s)*(I-S0*H).det()-(I-s*S1*J).det()) == 0
    assert sp.factor((1-r*s)*(1+r*s*(g-b)/(1-r*s))-(1-s*r*(b-(g-1)))) == 0

    # Project Q itself to each side mode before identifying H.
    a0, b0, c, h0 = sp.symbols("a0 b0 c h0")
    f1, f2 = x*a0+r*(c+h0), x*a0+r*(c-h0)
    q = s*(a0*b0+r*(c**2-h0**2)) + s**2*(sp.Rational(1,2)-v+x**2)*a0**2
    q -= s**2/(2*(1-r**2*s**2))*(f1**2+f2**2-2*r*s*f1*f2)
    diff = sp.hessian(q, [a0,c,b0,h0])-sp.diag(H, -2*r*s/(1-r*s))
    assert all(sp.factor(x0) == 0 for x0 in diff)


def scores(r, t, chi, v, w, step):
    """w[i] is the ordered list of a_i,b_i,c_i1,c_i2."""
    X, Y = [], []
    for a, b, c, d in w*step:
        gram = np.array([[1, a, chi, d], [a, 1, c, chi],
                         [chi, c, v, b], [d, chi, b, v]])
        B = np.linalg.cholesky(gram)
        X.append(B[:2])
        Y.append(B[2:]+r*chi*B[:2])
    X, Y = np.array(X), np.array(Y)
    C0 = np.eye(16)
    L = np.zeros_like(C0)
    xy = lambda p: slice(4*p, 4*p+4)  # copy, then side
    for i in range(2):
        j = 1-i
        for k in range(2):
            C0[xy(2*k+i),xy(2*k+j)] = r*np.outer(X[i,k],X[j,k])
        L[xy(i),xy(i+2)] = X[j,0].dot(X[j,1])*np.eye(4)
        L[xy(i),xy(j+2)] = r*np.outer(X[i,1],X[j,0])
    z = Y.transpose(1,0,2).ravel()
    direct = -0.5*z @ (np.linalg.solve(C0+t*(L+L.T),z)-np.linalg.solve(C0,z))
    return direct, X, Y


def endpoint(r, chi, X, Y):
    u = np.sum(X[:,0]*X[:,1], axis=1)
    s = np.sqrt(1-u*u)
    U = []
    gain = 0.
    for i in range(2):
        j = 1-i
        F, W = X[i].copy(), Y[i].copy()
        F[1] = (F[1]-u[i]*F[0])/s[i]
        W[1] = (W[1]-u[j]*W[0])/s[j]
        gain += 0.5*np.sum(Y[i]**2-W**2)
        U.append(F @ W.T)
    gain += (r*np.sum(U[0]*U[1].T)-0.5*r*r*np.sum(np.square(U)))/(1-r*r)
    return gain-2*r*(1+r)*chi**2


def central(r, t, chi, v, w):
    a, b = w[:,0], w[:,1]
    c = w[:,2:]
    k = chi*a[::-1,None]+r*c[::-1,::-1]
    gain = t*np.sum(a[::-1]*b+r*c[:,0]*c[::-1,1])
    gain += t*t*(chi**2-v)*np.sum(a*a)
    gain -= t*t/(2*(1-r*r*t*t))*np.sum(k*(k-r*t*k[::-1,::-1]))
    return gain


def check():
    cancellation()
    print("Symbolic mode Hessian and signed determinant cancellation verified.")
    rng = np.random.default_rng(478337)
    ep, quad = [], []
    for r in (-0.95, -0.5, 0., 0.5, 0.95):
        for _ in range(8):
            chi = rng.uniform(-0.5, 0.5)
            v = chi**2+rng.uniform(0.8, 1.5)
            w = rng.uniform(-1, 1, (2,4))
            direct, X, Y = scores(r, 1., chi, v, w, 0.2)
            ep.append(abs(direct-endpoint(r, chi, X, Y)))
            for t in (-1., -0.3, 0.25, 0.9, 1.):
                def fd(h):
                    return scores(r, t, chi, v, w, h)[0]/(h*h)
                h = 0.003
                finite_difference = (4*fd(h/2)-fd(h))/3
                quad.append(abs(finite_difference-central(r,t,chi,v,w)))
    print(f"Endpoint score comparison, {len(ep)} cases, max error {max(ep):.2g}")
    print(f"Central quadratic comparison, {len(quad)} cases, max error {max(quad):.2g}")
    assert max(ep) < 1e-11
    assert max(quad) < 1e-7


if __name__ == "__main__":
    check()
