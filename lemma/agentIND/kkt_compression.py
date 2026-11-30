"""Exact compression identity at a KKT point of q_M on B_M (any copy s, any unit e):

    q_M(Q Pi Q) = (2/3) m + (1/2) q_{M-1}(<e|Pi|e>) - 2 h_e,      Q = (1 - e e^T)_s,   m = q_M(Pi)/2,
    h_e = sum_i < (e e^T)_s x_i , (H[X])_i >   (H = one-site balance multipliers, traceless),

so Delta_s(e) := q_M(Pi) - q_M(Q Pi Q) = (4/3) m - (1/2) q_{M-1}(<e|Pi|e>) + 2 h_e.
At a pair-uniform copy C_e = 3<e|Pi|e> is in B_{M-1} and h_e = e^T K_s e with K_s = (H_s^{00} + H_s^{11})/3 (traceless).
usage: python kkt_compression.py M file.npy
"""
import sys
import numpy as np
from indlib import *

M = int(sys.argv[1]); X = np.load(sys.argv[2]); N = M - 1
q, gn, gfull, lam, Nm, gt = kkt(X, M)
_, Y = q_and_phiX(X, M)
# multipliers (same reconstruction as profile_kkt.py)
H = {}; k = 0
for s in range(M):
    for (i, j) in ((0, 0), (0, 1), (1, 1)):
        basis = SYM6 if i == j else E9
        A = sum(lam[k + u] * basis[u] for u in range(len(basis))) / 4 * (2 if i == j else 1)
        k += len(basis); H[(s, i, j)] = A
        if i != j: H[(s, j, i)] = A.T
HX = np.zeros_like(X)
for s in range(M):
    for i in range(2):
        for j in range(2):
            A0 = H[(s, i, j)] - np.trace(H[(s, i, j)]) / 3 * np.eye(3); H[(s, i, j)] = A0
            HX[:, i] += apply_site(A0, X[:, j], M, s)
Gam = X.T @ (Y - HX)
m = np.trace(Gam) / 2
print(f"M = {M}: m = {m:.10f} (q/2 = {q/2:.10f}), KKT residual {np.linalg.norm(Y - X @ Gam - HX):.1e}")
rng = np.random.default_rng(9)
for s in range(M):
    K = (H[(s, 0, 0)] + H[(s, 1, 1)]) / 3
    for trial in range(2):
        e = rng.normal(size=3); e /= np.linalg.norm(e)
        Pe = np.outer(e, e)
        PX = np.stack([apply_site(Pe, X[:, i], M, s) for i in range(2)], 1)
        QX = X - PX
        lhs = q_psd(QX, M)
        Ms = [mat(X[:, i], M, (s,))[0] for i in range(2)]
        L = np.stack([e @ Mx for Mx in Ms], 1)
        qd = q_psd(L, N)
        he = np.sum(PX * HX)
        rhs = (2 / 3) * m + 0.5 * qd - 2 * he
        dfct = strong_defect(proj_of(L), N)
        print(f"  copy {s}: q(QPiQ) = {lhs:.10f}  rhs = {rhs:.10f}  (diff {lhs-rhs:.1e});  r_(M-1)(3<e|Pi|e>) = {qd*9/2:.6f}, "
              f"h_e = {he:.2e}, e^T K e = {e @ K @ e:.2e}, defect(C_e) = {dfct:.1e}, Delta_s(e) = {q - lhs:.6f}")
