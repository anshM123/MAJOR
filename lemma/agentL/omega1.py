"""Necessary condition of the mechanism at n copies: G(z)=[[C(uu*),C(zu*)],[C(uz*),C(zz*)]] >= 0 for all z
(equivalent to Omega_{v,w}>=0 for all v+w=u_n).  Minimise lambda_min over z by random restarts + BFGS."""
import numpy as np, sys
from scipy.optimize import minimize
from sdp import params
def maps(d, a, b, c, e):
    L = lambda X: a*np.trace(X)*np.eye(d) + b*X.T
    M = lambda X: c*np.trace(X)*np.eye(d) + e*X
    return L, M
def Cn(X, d, n, a, b, c, e):
    # X on (C^d x C^d)^{(x)n}, ordering (A1,B1,A2,B2,...). apply L on A's, M on B's.
    T = X.reshape((d,)*(4*n))
    for s in range(2*n):
        coef = (a, b) if s % 2 == 0 else (c, e)
        # move axes s and s+2n to front
        T = np.moveaxis(T, [s, s+2*n], [0, 1])
        tr = np.einsum('ii...->...', T)
        if s % 2 == 0:
            new = coef[1]*np.swapaxes(T, 0, 1)
        else:
            new = coef[1]*T
        new = new + coef[0]*np.einsum('ij,...->ij...', np.eye(d), tr)
        T = np.moveaxis(new, [0, 1], [s, s+2*n])
    return T.reshape(X.shape)
def lam(z, u, d, n, p):
    G = np.block([[Cn(np.outer(u, u.conj()), d, n, *p), Cn(np.outer(z, u.conj()), d, n, *p)],
                  [Cn(np.outer(u, z.conj()), d, n, *p), Cn(np.outer(z, z.conj()), d, n, *p)]])
    G = (G + G.conj().T)/2
    return np.linalg.eigvalsh(G)[0]
if __name__ == '__main__':
    d, n, alpha, b = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
    p = params(d, alpha, b)
    u1 = np.eye(d).reshape(-1); u = u1
    for _ in range(n-1): u = np.kron(u, u1)  # ordering (A1B1)(A2B2)...
    D = len(u); rng = np.random.default_rng(0); best = np.inf
    f = lambda x: lam((x[:D]+1j*x[D:])/np.linalg.norm(x), u, d, n, p)
    for r in range(int(sys.argv[5]) if len(sys.argv) > 5 else 10):
        res = minimize(f, rng.normal(size=2*D), method='L-BFGS-B', options={'maxiter': 300})
        best = min(best, res.fun)
    print("d=%d n=%d alpha=%.4f b=%.3f e=%.4f: min_z lambda_min(G) = %.6g" % (d, n, alpha, b, p[3], best))
