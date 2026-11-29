"""Find critical zeros of q_n(t, .) on rank-two operators with t FREE.

Unknowns: A, B in C^{N x 2}, t real.  Residual: U^* Phi_t(C) and Phi_t(C) V with
U, V orthonormal frames of range/co-range and C normalised.  Report t, thickness.
usage: python3 find_crit.py n runs seed [t0]
"""
import sys
import numpy as np
from scipy.optimize import least_squares
from clib import Phi, thickness

n = int(sys.argv[1]); runs = int(sys.argv[2]); seed = int(sys.argv[3])
t0 = float(sys.argv[4]) if len(sys.argv) > 4 else None
N = 3 ** n
rng = np.random.default_rng(seed)


def unpack(x):
    A = (x[:2 * N] + 1j * x[2 * N:4 * N]).reshape(N, 2)
    B = (x[4 * N:6 * N] + 1j * x[6 * N:8 * N]).reshape(N, 2)
    return A, B, x[-1]


def resid(x):
    A, B, t = unpack(x)
    U, _ = np.linalg.qr(A); V, _ = np.linalg.qr(B)
    C = A @ B.conj().T
    C = C / np.linalg.norm(C)
    D = Phi(C, n, t)
    r1 = U.conj().T @ D
    r2 = D @ V
    r = np.concatenate([r1.ravel(), r2.ravel()])
    return np.concatenate([r.real, r.imag])


res = []
for k in range(runs):
    x0 = rng.standard_normal(8 * N + 1)
    x0[-1] = t0 if t0 is not None else rng.uniform(0.3, 0.7)
    sol = least_squares(resid, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
    A, B, t = unpack(sol.x)
    C = A @ B.conj().T; C /= np.linalg.norm(C)
    th, eu, ev = thickness(C, n)
    s = np.linalg.svd(C, compute_uv=False)[:3]
    print(f"run {k}: |r|={np.linalg.norm(sol.fun):.2e} t={t:.10f} thick={th:.4f} sv={s[0]:.4f},{s[1]:.4f},{s[2]:.1e}", flush=True)
    res.append((np.linalg.norm(sol.fun), t, th))
