"""Test the Ky Fan contraction inequality
    gamma_n(t) = sup_{rank C <= 2} || C - Phi_t(C) ||_(2) / ||C||_1      (Ky Fan 2-norm over trace norm)
and its Frobenius version  || C - Phi_t C ||_{(2),F} / ||C||_F.
If gamma_n(t) < 1 for t < 1/2 then (singular values of a critical zero C are singular values of
L = C - Phi_t C) there is no critical zero for t < 1/2.
usage: python3 kyfan_test.py n t runs seed [F]
"""
import sys
import numpy as np
from scipy.optimize import minimize
from clib import Phi

n = int(sys.argv[1]); t = float(sys.argv[2]); runs = int(sys.argv[3]); seed = int(sys.argv[4])
frob = len(sys.argv) > 5
N = 3 ** n
rng = np.random.default_rng(seed)


def ratio(x):
    A = (x[:2 * N] + 1j * x[2 * N:4 * N]).reshape(N, 2)
    B = (x[4 * N:6 * N] + 1j * x[6 * N:8 * N]).reshape(N, 2)
    C = A @ B.conj().T
    L = C - Phi(C, n, t)
    sL = np.linalg.svd(L, compute_uv=False)[:2]
    sC = np.linalg.svd(C, compute_uv=False)[:2]
    if frob:
        return np.sqrt(np.sum(sL ** 2)) / np.sqrt(np.sum(sC ** 2))
    return np.sum(sL) / np.sum(sC)


best = 0
for r in range(runs):
    x0 = rng.standard_normal(8 * N)
    res = minimize(lambda x: -ratio(x), x0, method='L-BFGS-B', options={'maxiter': 3000})
    val = -res.fun
    best = max(best, val)
    print(f"run {r}: ratio={val:.8f}", flush=True)
print("best", best)
