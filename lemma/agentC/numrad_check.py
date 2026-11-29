"""At n = 2 critical zeros (saved by inspect_crit.py), compare
   w(L)  (numerical radius of L = C - Phi_t(C) = alpha (x) I + I (x) beta)
   with s1(C) and with the bound t(3-2t) s1(C) proved for every rank-two C (Lemma W2 in C.md).
Lemma N2 needs w(L) >= s1(C); this holds when L is normal.
"""
import glob
import numpy as np
from clib import Phi, thickness


def numrad(L, m=2000):
    best = 0
    for th in np.linspace(0, 2 * np.pi, m, endpoint=False):
        H = (np.exp(1j * th) * L + np.exp(-1j * th) * L.conj().T) / 2
        best = max(best, np.linalg.eigvalsh(H)[-1])
    return best


for f in sorted(glob.glob('sol_n2_*.npy')):
    x = np.load(f); t = x[0].real; C = x[1:].reshape(9, 9)
    L = C - Phi(C, 2, t)
    s1 = np.linalg.svd(C, compute_uv=False)[0]
    w = numrad(L)
    th, _, _ = thickness(C, 2)
    X = np.trace(C.reshape(3, 3, 3, 3), axis1=1, axis2=3)
    nonnormal = np.linalg.norm(X @ X.conj().T - X.conj().T @ X)
    print(f"{f}: t={t:.5f} thick={th:.3f} w(L)/s1={w / s1:.4f} t(3-2t)={t * (3 - 2 * t):.4f} ||[X,X*]||={nonnormal:.2e}")
