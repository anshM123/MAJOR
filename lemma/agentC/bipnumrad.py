"""Bipartite-product test vectors l = x (x) y (x on copy 1, y on copies 2..n, y entangled).
(a) check:  sup over rank-two C and such l of |<l| C - Phi_t C |l>| / s1(C)   (is it < 1 for t < 1/2 ?)
(b) at saved critical zeros: max over such l (all n cuts {i}|rest) of |<l|L|l>| / s1(C).
usage: python3 bipnumrad.py n check t trials seed | python3 bipnumrad.py n 'glob'
"""
import sys, glob
import numpy as np
from scipy.optimize import minimize
from clib import Phi

n = int(sys.argv[1]); N = 3 ** n; M = 3 ** (n - 1)


def bipvec(x, cut=0):
    a = x[:3] + 1j * x[3:6]; a /= np.linalg.norm(a)
    b = x[6:6 + M] + 1j * x[6 + M:6 + 2 * M]; b /= np.linalg.norm(b)
    v = np.kron(a, b).reshape([3] * n)
    v = np.moveaxis(v, 0, cut)
    return v.ravel()


if sys.argv[2] == 'check':
    t = float(sys.argv[3]); trials = int(sys.argv[4]); rng = np.random.default_rng(int(sys.argv[5]))
    worst = 0
    for k in range(trials):
        def f(y):
            A = (y[:2 * N] + 1j * y[2 * N:4 * N]).reshape(N, 2)
            B = (y[4 * N:6 * N] + 1j * y[6 * N:8 * N]).reshape(N, 2)
            C = A @ B.conj().T
            L = C - Phi(C, n, t)
            l = bipvec(y[8 * N:])
            return -abs(np.vdot(l, L @ l)) / np.linalg.svd(C, compute_uv=False)[0]
        res = minimize(f, rng.standard_normal(8 * N + 6 + 2 * M), method='L-BFGS-B', options={'maxiter': 5000})
        worst = max(worst, -res.fun)
        print(f"trial {k}: {-res.fun:.6f}", flush=True)
    print("worst", worst)
else:
    rng = np.random.default_rng(0)
    for fn in sorted(glob.glob(sys.argv[2])):
        x = np.load(fn); t = x[0].real; C = x[1:].reshape(N, N)
        L = C - Phi(C, n, t); s1 = np.linalg.svd(C, compute_uv=False)[0]
        best = 0
        for cut in range(n):
            for r in range(10):
                g = lambda y: -abs(np.vdot(bipvec(y, cut), L @ bipvec(y, cut)))
                res = minimize(g, rng.standard_normal(6 + 2 * M), method='BFGS')
                best = max(best, -res.fun)
        print(f"{fn}: t={t:.5f} w_bip(L)/s1={best / s1:.4f}")
