# is <x y|A^-_n|x y> >= 0 when x^T y = 0 ?  (2-point polarisation of Q_n); also symmetrised version
import numpy as np
from scipy.optimize import minimize
I9 = np.eye(9); F = np.zeros((9, 9))
for a in range(3):
    for b in range(3):
        F[a*3+b, b*3+a] = 1
Om = np.eye(3).ravel(); D = np.outer(Om, Om)
X = 2*F - I9; Y = 2*D - I9
def op(M, n):
    out = np.ones((1, 1))
    for _ in range(n): out = np.kron(out, M)
    return out
def perm_pairs(n):
    # reorder (x-site1..n, y-site1..n) -> (s1x s1y s2x s2y ...)
    return [i for s in range(n) for i in (s, n+s)]
rng = np.random.default_rng(0)
for n in (1, 2, 3):
    Am = op(X, n) - op(Y, n)
    p = perm_pairs(n)
    def val(v, sym):
        x = v[:3**n] + 1j*v[3**n:2*3**n]; y = v[2*3**n:3*3**n] + 1j*v[3*3**n:]
        # project y to make x^T y = 0
        y = y - (x @ y) / (x @ x.conj()).real * x.conj() if False else y - (x @ y)/(np.vdot(x.conj(), x.conj())) * x.conj()
        x = x/np.linalg.norm(x); y = y/np.linalg.norm(y)
        u = np.kron(x, y)
        if sym: u = (u + np.kron(y, x))/2
        u = u.reshape([3]*(2*n)).transpose(p).ravel()
        return np.real(np.vdot(u, Am @ u)) / np.linalg.norm(u)**2
    for sym in (False, True):
        best = 1e9
        for t in range(20):
            r = minimize(val, rng.standard_normal(4*3**n), args=(sym,), method='BFGS')
            best = min(best, r.fun)
        print(n, 'sym' if sym else 'raw', best)
