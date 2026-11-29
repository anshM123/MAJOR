"""Product numerical radius w_prod(L) = max over product unit l of |<l|L|l>|, L = C - Phi_t(C),
at saved critical zeros; compare with s1(C) and with the bound of Lemma W_n,
1 - (1-2t)(1-t)^(n-1) (valid for t <= 1/2).  Also a random check of Lemma W_n itself.
usage: python3 prodnumrad.py n 'glob' | python3 prodnumrad.py n check t trials seed
"""
import sys, glob
import numpy as np
from scipy.optimize import minimize
from clib import Phi

n = int(sys.argv[1])
N = 3 ** n


def prodvec(x):
    v = np.ones(1, dtype=complex)
    for i in range(n):
        z = x[6 * i:6 * i + 3] + 1j * x[6 * i + 3:6 * i + 6]
        v = np.kron(v, z / np.linalg.norm(z))
    return v


def wprod(L, restarts=30, rng=np.random.default_rng(0)):
    best = 0
    for r in range(restarts):
        f = lambda x: -abs(np.vdot(prodvec(x), L @ prodvec(x)))
        res = minimize(f, rng.standard_normal(6 * n), method='BFGS')
        best = max(best, -res.fun)
    return best


if sys.argv[2] == 'check':
    t = float(sys.argv[3]); trials = int(sys.argv[4]); rng = np.random.default_rng(int(sys.argv[5]))
    bound = 1 - (1 - 2 * t) * (1 - t) ** (n - 1)
    worst = 0
    for k in range(trials):
        # adversarial: maximise |<l|L|l>| / s1(C) jointly over C (rank 2) and product l
        def f(y):
            A = (y[:2 * N] + 1j * y[2 * N:4 * N]).reshape(N, 2)
            B = (y[4 * N:6 * N] + 1j * y[6 * N:8 * N]).reshape(N, 2)
            C = A @ B.conj().T
            L = C - Phi(C, n, t)
            l = prodvec(y[8 * N:])
            return -abs(np.vdot(l, L @ l)) / np.linalg.svd(C, compute_uv=False)[0]
        res = minimize(f, rng.standard_normal(8 * N + 6 * n), method='L-BFGS-B', options={'maxiter': 4000})
        worst = max(worst, -res.fun)
        print(f"trial {k}: ratio {-res.fun:.8f}  bound {bound:.8f}", flush=True)
    print("worst", worst, "bound", bound)
else:
    for f in sorted(glob.glob(sys.argv[2])):
        x = np.load(f); t = x[0].real; C = x[1:].reshape(N, N)
        L = C - Phi(C, n, t)
        s1 = np.linalg.svd(C, compute_uv=False)[0]
        print(f"{f}: t={t:.5f} w_prod(L)/s1={wprod(L) / s1:.4f}  ||L||/s1={np.linalg.norm(L, 2) / s1:.4f}")
