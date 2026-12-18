"""Nonrigorous diagnostics for the upper bound. Run with NumPy/SciPy, single-thread BLAS.

Uses a direct 6-dimensional realization of each Gram matrix. Compares
the constrained Gaussian minimization with the scalar saddle and checks
local gradients and curvature by centered differences in all 21 variables.
This does not certify an interval of payoff correlations.
"""
import numpy as np
from scipy.special import log_ndtr, roots_hermitenorm
from scipy.optimize import root
from scipy.linalg import null_space

nd, wt = roots_hermitenorm(48)
Z0, H0 = [a.ravel() for a in np.meshgrid(nd, nd)]
W = np.outer(wt, wt).ravel() / (2 * np.pi)
LOG2PI = np.log(2 * np.pi)
SQRT2PI = np.sqrt(2 * np.pi)


def logj(x):
    return .5 * (LOG2PI + x * x) + log_ndtr(x)


def ray(a):
    ev = a + np.exp(-logj(a))
    return ev, 1 + a * ev


def setup(r, pars):
    q, mu, eta, lam, nu, p, chi = pars
    D, B, T, th = 1 - q, np.sqrt(q), np.sqrt(mu), r * chi
    rho = r * eta / (B * T)
    Z, H = Z0, rho * Z0 + np.sqrt(1 - rho**2) * H0
    c, h = B * Z, T * H
    L = np.sqrt(lam + th**2 / D)
    a, b = (h + th * (nu - c) / D) / L, (nu - c) / np.sqrt(D)
    la = logj(a) + .5 * np.log(p) - np.log(L)
    lb = logj(b) + .5 * np.log(D)
    norm = np.logaddexp(la, lb)
    P = np.exp(la - norm)
    m, x2 = [P * v / L**i for i, v in enumerate(ray(a), 1)]
    slack, slack2 = [(1-P) * v * D**(i/2) for i, v in enumerate(ray(b), 1)]
    g = nu - slack
    y2 = nu**2 - 2 * nu * slack + slack2
    psi = (g - c - th * m) / D
    mh = x2 - m**2
    mc = (m * slack - th * mh) / D
    pc = (y2 - g**2 - 2*th*m*slack + th**2*mh - D) / D**2
    f = np.array([m**2, psi**2, m*psi, P, mh, mc, psi]) @ W
    err = f - [q, mu, eta, p, D, chi, 0]
    rate = 2 * W @ (norm - .5 * (LOG2PI + np.log(D) + b*b))
    return err, rate, (Z,H,m,psi,g,y2), W @ pc + lam


def op(z, q, mu, th, lam, field_gram):
    """Observation matrix built in ordinary Frobenius coordinates."""
    B,T = np.sqrt(q),np.sqrt(mu)
    vectors=[]
    for i,j in [(0,1),(1,0)]:
        b,a,nu,xz,xp,yz,yh,ym,yy,xy = z[i]
        M = np.zeros((6,6))
        M[:4,:4] = field_gram
        M[4,:4] = [xz,a,B*b,xp]
        M[4,4] = 1
        M[5,:] = [yz,yh,ym,T*z[j,1]-lam*B*z[j,0]+th*z[j,4],xy,yy]
        vectors.append(np.linalg.cholesky(M))
    rows, targets, mask, extra = [],[],[],[]
    d0 = 0
    for i,j in [(0,1),(1,0)]:
        Z,H,m,ps,x,y = vectors[i]
        Z2,H2,m2,ps2,x2,y2 = vectors[j]
        g = B*Z+(1-q)*ps+th*m
        l = T*H2-lam*m2+th*ps2
        M,Q = m2/B,-ps/T
        e = (x2-z[j,0]*M)/np.sqrt(1-z[j,0]**2)
        d0 += (y-z[j,0]*Z)@(y-z[j,0]*Z) / (1-z[j,0]**2)
        obs, vals = [],[]
        for v in np.eye(6):
            obs.append(np.outer(v,M).ravel())
            vals.append(v@g/B)
        for v in null_space(M[None]).T:
            obs.append(np.outer(Q,v).ravel())
            vals.append(-v@l/T)
        for v in null_space(Q[None]).T:
            obs.append(np.outer(v,e).ravel())
            vals.append(v@(y-z[j,0]*g/B)/np.sqrt(1-z[j,0]**2))
        rows.append(np.array(obs))
        targets += vals
        mask += [True]*11+[False]*5
        extra.append([(M@(ps2/T))**2,(e@(ps2/T))**2])
    return rows, np.array(targets), np.array(mask), np.array(extra), d0


def test(r):
    sol = root(lambda t: setup(r,t)[0],
               [.26715,.05534,-.01836,.34406,.83063,.30351,.37754], tol=1e-12)
    err,S,data,pcerr = setup(r,sol.x)
    assert max(np.abs(err)) < 1e-10 and abs(pcerr) < 1e-10
    q,mu,eta,lam,nu,p,chi = sol.x
    B,T,D,th = np.sqrt(q),np.sqrt(mu),1-q,r*chi
    Z,H,m,psi,g,y2 = data
    M,Q = m/B,-psi/T
    field = np.array([Z,H,m,psi])
    field_gram = (field*W)@field.T
    A = T*D+th*eta/T
    zz = A+B
    aux = np.array([Z*m,psi*m,Z*g,H*g,m*g,y2,nu*m])@W
    center = np.r_[B,A,nu,aux]
    start = np.r_[center,center,np.sqrt(p)]
    slopes = np.array([[.98095937,-.04303935,.11294804,-.26443644],
                       [.28955848,.74083061,-2.81498894,-.52359535]])
    def value(V, check=False):
        z = V[:20].reshape(2,10)
        P = V[-1]**2
        rows,u,mask,ex,d0 = op(z,q,mu,th,lam,field_gram)
        C = np.eye(32)
        C[:16,16:] = r * rows[0] @ rows[1].reshape(16,6,6).transpose(0,2,1).reshape(16,36).T
        C[16:,:16] = C[:16,16:].T
        F = (u @ np.linalg.solve(C,u) - u[mask] @ np.linalg.solve(C[mask][:,mask],u[mask]))/2
        if check:
            assert abs(F-(1-D*lam+th*chi))<1e-10
        out = -F + d0/2 - .5*np.log1p(-r*r*ex[:,1]/(1-r*r*ex[:,0])).sum()
        for i,j in [(0,1),(1,0)]:
            w,a = z[j,:2]
            tie = z[i,2]
            d,s = 1-w*w, (z[i,0]+z[i,1]-zz)/2
            L,R = slopes@[s,w-B,a-A,tie-nu]+[lam,0]
            t = .01*(z[i,3:]-aux)
            out -= a*a/(2*d)+th*(z[i,9]-B*z[i,3])/D-th**2/(2*D)
            out += L/2-s*zz-s*s-T*a-(w+a-zz)**2/4+(a+d*R)**2/(2*d)
            out += R*th*(z[j,4]-w*eta/B)/T - t@z[i,3:] - P/2
            c = w*Z+d*R*Q
            # Active ray x > 0, y = tie
            py = 1/d - 2*t[5]
            hy = c/d+t[2]*Z+t[3]*H+t[4]*m
            px = L + th*th/D
            hx = T*H+s*(M+H)+th*(tie-B*Z)/D+t[0]*Z+t[1]*psi+t[6]*tie
            la = .5*np.log(P/px)+logj(hx/np.sqrt(px))
            lb = -.5*np.log(py)+logj((py*tie-hy)/np.sqrt(py))
            out += W@(-.5*(LOG2PI+np.log(d)+c*c/d)-py*tie*tie/2+hy*tie+np.logaddexp(la,lb))
        return out
    v0 = value(start,True)
    h = 1e-5
    E = np.eye(len(start))*h
    vs = np.array([[value(start+d),value(start-d)] for d in E])
    grad = np.max(abs(vs[:,0]-vs[:,1]))/(2*h)
    Hess = np.diag((vs.sum(axis=1)-2*v0)/h**2)
    for i in range(len(start)):
        for j in range(i):
            v = sum(a*b*value(start+a*E[i]+b*E[j]) for a in [-1,1] for b in [-1,1])
            Hess[i,j] = Hess[j,i] = v/(4*h*h)
    emax = np.linalg.eigvalsh(Hess)[-1]
    print('r=%+.4f   |U-S|=%.3e   max|grad|=%.3e   maxeig=%.6f'%(r,abs(v0-S),grad,emax))
    assert abs(v0-S)<1e-10 and grad<1e-6 and emax<-.001


if __name__=='__main__':
    for r in [-.001,0,.001]:
        test(r)
