"""Weighted coercivity of the exact normal Hessian: min over normal theta of Q2/(mu ||theta||_w^2),
||theta||_w^2 = ||A||^2 + sum_y a_{k(y)} (|B[:,y]|^2 + |E[y,:]|^2/2), a_k = (5/3)^k.
Also checks block-diagonality of Q2 in the excitation level k."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import eigh
from remainder_ratios import setup
for n in [int(a) for a in sys.argv[1:]] or [2, 3, 4]:
    ctx = setup(n)
    H, Nb, wt, m = ctx['H'], ctx['Nb'], ctx['wt'], ctx['m']
    Hn = Nb.T @ H @ Nb / m
    Wn = Nb.T @ (wt[:, None] * Nb)
    ev = eigh(Hn, Wn, eigvals_only=True)
    # block structure: level of each coordinate
    lev = np.round(np.log(wt) / np.log(5 / 3)).astype(int)
    off = 0.0
    for a in range(lev.max() + 1):
        for b in range(lev.max() + 1):
            if a != b:
                off = max(off, np.abs(H[np.ix_(lev == a, lev == b)]).max() / m)
    print(f"n={n}: min Q2/(mu |theta|_w^2) on normal space = {ev.min():.6f};  max |Q2 coupling between levels| = {off:.2e}")
    # per-level minimum (Frobenius) on the normal space restricted to a level
    for k in range(lev.max() + 1):
        sel = (lev == k)
        P = Nb @ Nb.T
        Pk = P[np.ix_(sel, sel)]
        w_, V_ = np.linalg.eigh(Pk)
        Bk = V_[:, w_ > 0.999]
        if Bk.shape[1] == 0:
            continue
        evk = np.linalg.eigvalsh(Bk.T @ H[np.ix_(sel, sel)] @ Bk / m)
        print(f"    level k={k}: normal dim {Bk.shape[1]:4d}, min Q2/(mu|.|_F^2) = {evk.min():.6f}, /a_k = {evk.min()/(5/3)**k:.6f}")
