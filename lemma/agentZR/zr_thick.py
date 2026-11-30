"""Thickness-constrained minimisation of q_N(1/2, P) over real rank-two projectors P (range = co-range):
minimise q_N(P) subject to lambda_min(Tr_{other copies} P) >= theta0 at every copy (penalty continuation).
A thick zero (a zero that is not thin at any copy) would show up as q -> 0 at fixed theta0 > 0.
usage: python zr_thick.py N nstarts seed theta0 [theta0 ...]
"""
import sys, time
import numpy as np
from scipy.optimize import minimize
from zrlib import *
from zrlib import _mat, _unmat

N, nst, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
thetas = [float(a) for a in sys.argv[4:]]
D = 3 ** N
wq = weights_q(N)
rng = np.random.default_rng(seed)


def make(theta0, mu):
    def fun(xflat):
        X = xflat.reshape(D, 2)
        Xh, R = orth(X)
        f, Y = fw_and_phi(Xh, N, wq)
        A = 2 * Y                      # gradient matrix of q w.r.t. P is 2 Phi(P)
        pen = 0.0
        for s in range(N):
            M = np.stack([_mat(Xh[:, a], N, (s,))[0] for a in range(2)])
            rho = sum(M[a] @ M[a].T for a in range(2))
            lam, V = np.linalg.eigh(rho)
            viol = np.maximum(theta0 - lam, 0)
            pen += mu * np.sum(viol ** 2)
            H = V @ np.diag(-2 * mu * viol) @ V.T           # dh/drho
            for a in range(2):
                Kc = [r for r in range(N) if r != s]
                A[:, a] += _unmat(H @ M[a], N, (s,), Kc)
        G = 2 * (A - Xh @ (Xh.T @ A))
        return f + pen, (G @ np.linalg.inv(R).T).reshape(-1)
    return fun


for theta0 in thetas:
    vals = []
    for st in range(nst):
        x = rng.normal(size=2 * D)
        for mu in (10, 100, 1e3, 1e4, 1e5):
            r = minimize(make(theta0, mu), x, jac=True, method='L-BFGS-B',
                         options={'maxiter': 4000, 'gtol': 1e-11, 'ftol': 1e-15})
            x = r.x
        Xh, _ = orth(x.reshape(D, 2))
        q, Y = fw_and_phi(Xh, N, wq)
        lm = local_min_eigs(Xh, N)
        vals.append((q, min(lm)))
        np.save(f"thick_N{N}_th{theta0}_s{seed}_{st}.npy", Xh)
        print(f"N={N} theta0={theta0} start {st}: q = {q:.6e}, local min eigs {np.round(lm, 5)}, q/(theta*||P||^2) = {q/(2*min(lm)):.4f}", flush=True)
    qb = min(v[0] for v in vals)
    print(f"== N={N} theta0={theta0}: min q = {qb:.6e}, min q/(theta0*||P||^2) = {qb/(2*theta0):.4f}", flush=True)
