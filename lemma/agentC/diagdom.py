"""Test 'top-eigenvector dominance' for Hermitian rank-two C = v v^* + s u u^* (u ⊥ v, |s| <= 1):
     Delta(C) = <v| Phi_t(C) |v>  >  0 ?
At n = 2 the proof of Lemma H2 uses this only along product eigenvectors of L; the general-n
version (for every C) would give Hermitian EP_n, hence (Prop. 4) everything.  We minimise Delta.
usage: python3 diagdom.py n t runs seed
"""
import sys
import numpy as np
from scipy.optimize import minimize
from clib import Phi

n = int(sys.argv[1]); t = float(sys.argv[2]); runs = int(sys.argv[3]); seed = int(sys.argv[4])
N = 3 ** n
rng = np.random.default_rng(seed)


def delta(x):
    v = x[:N] + 1j * x[N:2 * N]
    u = x[2 * N:3 * N] + 1j * x[3 * N:4 * N]
    s = np.tanh(x[-1])
    v = v / np.linalg.norm(v)
    u = u - v * np.vdot(v, u); u = u / np.linalg.norm(u)
    C = np.outer(v, v.conj()) + s * np.outer(u, u.conj())
    return np.real(np.vdot(v, Phi(C, n, t) @ v))


best = 1e9
for r in range(runs):
    res = minimize(delta, rng.standard_normal(4 * N + 1), method='L-BFGS-B', options={'maxiter': 5000})
    best = min(best, res.fun)
    print(f"run {r}: min Delta = {res.fun:.6e}", flush=True)
print("best", best, " (1-2t)(1-t)^(n-1) =", (1 - 2 * t) * (1 - t) ** (n - 1))
