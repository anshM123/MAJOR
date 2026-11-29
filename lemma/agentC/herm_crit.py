"""Hermitian critical zeros of q_n(t, .) with t free:  C = U diag(s) U^*, residual U^* Phi_t(C).
Lemma H2 (proved in C.md) says that at n = 2 every such solution has t >= 1/2.
usage: python3 herm_crit.py n runs seed t0
"""
import sys
import numpy as np
from scipy.optimize import least_squares
from clib import Phi, thickness

n = int(sys.argv[1]); runs = int(sys.argv[2]); seed = int(sys.argv[3]); t0 = float(sys.argv[4])
N = 3 ** n
rng = np.random.default_rng(seed)


def unpack(x):
    A = (x[:2 * N] + 1j * x[2 * N:4 * N]).reshape(N, 2)
    s = x[4 * N:4 * N + 2]
    return A, s, x[-1]


def resid(x):
    A, s, t = unpack(x)
    U, _ = np.linalg.qr(A)
    C = U @ np.diag(s) @ U.conj().T
    C = C / np.linalg.norm(C)
    D = Phi(C, n, t)
    r = (U.conj().T @ D).ravel()
    return np.concatenate([r.real, r.imag])


for k in range(runs):
    x0 = rng.standard_normal(4 * N + 3); x0[-1] = t0
    sol = least_squares(resid, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
    A, s, t = unpack(sol.x)
    U, _ = np.linalg.qr(A)
    C = U @ np.diag(s) @ U.conj().T; C /= np.linalg.norm(C)
    th, _, _ = thickness(C, n)
    ev = np.sort(np.linalg.eigvalsh(C))
    np.save(f"herm_n{n}_s{seed}_{k}.npy", np.array([t] + list(C.ravel())))
    print(f"run {k}: |r|={np.linalg.norm(sol.fun):.1e} t={t:.8f} thick={th:.4f} eig={ev[0]:.3f},{ev[-1]:.3f}")
