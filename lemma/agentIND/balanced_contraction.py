"""Exactly balanced two-copy contractions at a minimiser: find unit om on a pair with defect(P_om) = 0, describe om,
the set of such om (local dimension by the Hessian of the defect), and the contracted plane.
usage: python balanced_contraction.py M file.npy a b [nstarts]
"""
import sys
import numpy as np
from scipy.optimize import minimize
from indlib import *

M = int(sys.argv[1]); X = np.load(sys.argv[2]); a, b = int(sys.argv[3]), int(sys.argv[4])
nst = int(sys.argv[5]) if len(sys.argv) > 5 else 12
N = M - 2
rng = np.random.default_rng(11)
qM = q_and_phiX(X, M)[0]
Xb = pair_blocks(X, M, a, b)


def unit(v):
    return v / np.linalg.norm(v)


def defect(om):
    L, _ = contract(Xb, om)
    G = L.T @ L
    # balanced projector up to scale: Gram prop. to identity AND balanced range
    return strong_defect(proj_of(L), N) + np.sum((G / np.trace(G) - np.eye(2) / 2) ** 2)


sols = []
for st in range(nst):
    r = minimize(lambda v: defect(unit(v)), rng.normal(size=9), method='BFGS', options={'gtol': 1e-12, 'maxiter': 2000})
    om = unit(r.x)
    if om[np.argmax(np.abs(om))] < 0: om = -om
    sols.append((r.fun, om))
sols.sort(key=lambda z: z[0])
print(f"M = {M}, pair ({a},{b}), r_M = {qM/2:.8f}")
for f, om in sols:
    print(f"   defect {f:.2e}  om = {np.round(om, 4).tolist()}  sv(om as 3x3) = {np.round(np.linalg.svd(om.reshape(3, 3))[1], 4).tolist()}")
good = [om for f, om in sols if f < 1e-12]
print(f"   {len(good)} of {nst} starts end at an exactly balanced contraction")
if good:
    G = np.array(good)
    sv = np.linalg.svd(G, compute_uv=False)
    print(f"   singular values of the stacked solutions (span dimension): {np.round(sv, 4).tolist()}")
    om = good[0]
    # local dimension of the zero set: Hessian of the defect on the tangent space of S^8 at om
    h = 1e-4; B = np.linalg.qr(np.column_stack([om, rng.normal(size=(9, 8))]))[0][:, 1:]
    Hm = np.zeros((8, 8))
    f0 = defect(om)
    for i in range(8):
        for j in range(8):
            e1, e2 = B[:, i] * h, B[:, j] * h
            Hm[i, j] = (defect(unit(om + e1 + e2)) - defect(unit(om + e1 - e2)) - defect(unit(om - e1 + e2))
                        + defect(unit(om - e1 - e2))) / (4 * h * h)
    print(f"   Hessian of the defect at om (tangent to S^8): eigenvalues {np.round(np.linalg.eigvalsh(Hm), 6).tolist()}")
    L, _ = contract(Xb, om)
    G = L.T @ L
    P = proj_of(L)
    qN = q_psd(P, N)
    print(f"   contracted Gram = {np.round(G, 6).tolist()} (weight of Pi on om: Tr G / 2 = {np.trace(G)/2:.6f})")
    print(f"   contracted plane: r_N = {qN/2:.8f}; ratio r_N / r_M = {qN/qM:.4f}")
    np.save(f"balcontr_M{M}_{a}{b}.npy", P)
    np.save(f"balcontr_om_M{M}_{a}{b}.npy", om)
