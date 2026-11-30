"""Strongly balanced real planes at N copies spanned by two CYCLICALLY INVARIANT real vectors (x, y invariant under
the cyclic shift of the copies), minimising q_N(1/2, P) with the strong-balance penalty.  The sum over the 2^N kept
sets K is reduced to cyclic orbits (for N = 9: 60 necklaces instead of 512 subsets).  This is a restricted search:
its minimum is an upper bound for the minimum over the whole balanced class.
usage: python zr_cyclic9.py N nstarts seed maxiter mu1,mu2,...
"""
import sys, time, itertools
import numpy as np
from scipy.optimize import minimize
from zrlib import *
from zrlib import _mat, _unmat

N, nst, seed, maxit = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
mus = [float(a) for a in sys.argv[5].split(',')]
D = 3 ** N
rng = np.random.default_rng(seed)
T = np.arange(D).reshape([3] * N)
shift = np.moveaxis(T, 0, -1).reshape(-1)          # index permutation of the cyclic shift


def sym(v):
    out = np.zeros_like(v); w = v.copy()
    for _ in range(N):
        out += w; w = w[shift]
    return out / N


# orbit representatives with multiplicities
reps = {}
for K in subsets(N):
    key = min(tuple(sorted(((s + g) % N) for s in K)) for g in range(N))
    reps[key] = reps.get(key, 0) + 1


def weights(mu):
    w = {}
    for K, m in reps.items():
        wk = (-0.5) ** (N - len(K))
        if len(K) == N - 1: wk += 3 * mu
        w[K] = m * wk
    return w


def fun_factory(mu):
    w = weights(mu)
    def fun(xflat):
        X = xflat.reshape(D, 2)
        Xs = np.stack([sym(X[:, 0]), sym(X[:, 1])], 1)
        Xh, R = orth(Xs)
        f, Y = fw_and_phi(Xh, N, w)
        Y = np.stack([sym(Y[:, 0]), sym(Y[:, 1])], 1)
        G = 4 * (Y - Xh @ (Xh.T @ Y))
        G = G @ np.linalg.inv(R).T
        G = np.stack([sym(G[:, 0]), sym(G[:, 1])], 1)
        return f, G.reshape(-1)
    return fun


wq = weights_q(N)
for st in range(nst):
    t0 = time.time()
    x = rng.normal(size=2 * D)
    for mu in mus:
        r = minimize(fun_factory(mu), x, jac=True, method='L-BFGS-B', options={'maxiter': maxit, 'gtol': 1e-10, 'ftol': 1e-14})
        x = r.x
        X = x.reshape(D, 2); Xh, _ = orth(np.stack([sym(X[:, 0]), sym(X[:, 1])], 1))
        qq, _ = fw_and_phi(Xh, N, {K: m * (-0.5) ** (N - len(K)) for K, m in reps.items()})
        print(f"   mu={mu}: q = {qq:.6f}, nit {r.nit} ({time.time()-t0:.0f}s)", flush=True)
    weak, strong = balance_residuals(Xh, N)
    print(f"N={N} cyclic strong start {st}: q_N = {qq:.6f} (q/||P||^2 = {qq/2:.6f}), weak res {weak:.1e}, B1 {strong:.1e}", flush=True)
    np.save(f"cyc_N{N}_s{seed}_{st}.npy", Xh)
