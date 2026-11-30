"""Uniformity profile, KKT multipliers and the pair identity I1 at a KKT point of q_M on B_M.

  * D_T = sum_ij ||rho_T^{ij} - delta_ij I/3^|T| ||^2 for |T| = 2, 3, and B_2, B_3 (enumerator data);
  * one-site multipliers H_s^{ij} (traceless), Gamma = X^T Phi X, and the KKT residual
        Phi(Pi) X - X Gamma - sum_s H_s[X]  (should vanish at a KKT point);
  * identity I1 for random unit om on a pair p (exact at KKT points):
        b_M(Q_om Pi, Pi) = Tr[Gamma G_om] + sum_{s in R} sum_ij Tr[H_s^{ij} rho_s^{(om) ji}] + (pair-site terms),
    with G_om the Gram matrix of the contracted vectors <om|x_i> and rho_s^{(om)} their one-site cross marginals.
usage: python profile_kkt.py M file.npy
"""
import sys, itertools
import numpy as np
from math import comb
from indlib import *

M = int(sys.argv[1]); X = np.load(sys.argv[2]); N = M - 2
q, gn, gfull, lam, Nm, gt = kkt(X, M)
print(f"M = {M}: q = {q:.10f}, |grad| = {gfull:.3e}, |grad_tan| = {gn:.2e}, defect {strong_defect(X, M):.1e}")

# --- uniformity profile
S = {}
for t in (2, 3):
    tot = 0.0; per = []
    for T in itertools.combinations(range(M), t):
        Ms = [mat(X[:, i], M, T)[0] for i in range(2)]
        d = 0.0
        for i in range(2):
            for j in range(2):
                r = Ms[i] @ Ms[j].T - (np.eye(3 ** t) / 3 ** t if i == j else 0)
                d += np.sum(r * r)
        per.append(d); tot += 3 ** t * d
    S[t] = tot
    print(f"   |T| = {t}: D_T min {min(per):.4e} max {max(per):.4e}")
B2 = S[2] / 2
B3 = (S[3] - comb(M - 2, 1) * 2 * B2) / 2
print(f"   B_2 = {B2:.6f}, B_3 = {B3:.6f}   (dual-form terms 5^-2 B2 = {B2/25:.5f}, 5^-3 B3 = {B3/125:.5f})")

# --- multipliers (traceless), Gamma
H = {}
k = 0
for s in range(M):
    for (i, j) in ((0, 0), (0, 1), (1, 1)):
        basis = SYM6 if i == j else E9
        A = sum(lam[k + u] * basis[u] for u in range(len(basis))) / 4 * (2 if i == j else 1)
        k += len(basis)
        H[(s, i, j)] = A
        if i != j:
            H[(s, j, i)] = A.T
_, Y = q_and_phiX(X, M)
HX = np.zeros_like(X)
for s in range(M):
    for i in range(2):
        for j in range(2):
            A = H[(s, i, j)]; A0 = A - np.trace(A) / 3 * np.eye(3)
            H[(s, i, j)] = A0
            HX[:, i] += apply_site(A0, X[:, j], M, s)
Gam = X.T @ (Y - HX)
res = Y - X @ Gam - HX
print(f"   Gamma = {np.round(Gam, 6).tolist()}, Tr Gamma - q = {np.trace(Gam) - q:.2e}; KKT residual {np.linalg.norm(res):.2e} "
      f"(|Phi X| = {np.linalg.norm(Y):.3f})")
print("   ||H_s|| per site:", [round(float(np.sqrt(sum(np.sum(H[(s, i, j)] ** 2) for i in range(2) for j in range(2)))), 5)
                              for s in range(M)])

# --- identity I1 on pair (0, 1)
rng = np.random.default_rng(3)
a, b = 0, 1
Xb = pair_blocks(X, M, a, b)
for trial in range(3):
    om = rng.normal(size=9); om /= np.linalg.norm(om)
    Q = np.kron(np.outer(om, om), np.eye(3 ** N))       # pair = leading copies (0,1)
    QX = Q @ X
    lhs = np.sum(Y * QX)                                # <Q X, Phi(Pi) X> = b_M(Q Pi, Pi)
    L, _ = contract(Xb, om)
    G = L.T @ L
    rest = 0.0
    for s in range(2, M):
        for i in range(2):
            for j in range(2):
                rho = mat(L[:, i], N, (s - 2,))[0] @ mat(L[:, j], N, (s - 2,))[0].T
                rest += np.sum(H[(s, i, j)] * rho)
    pairt = 0.0
    for s in (0, 1):
        for i in range(2):
            for j in range(2):
                pairt += QX[:, i] @ apply_site(H[(s, i, j)], X[:, j], M, s)
    print(f"   I1 check: lhs {lhs:.10f}  Tr[Gamma G] {np.trace(Gam @ G):.10f}  rest-site multiplier term {rest:.3e}  "
          f"pair-site term {pairt:.3e}  residual {lhs - np.trace(Gam @ G) - rest - pairt:.2e}")

# --- how active is the balance constraint?  Grassmannian gradient (I - P) Phi(P) X versus Phi(P) X
Gr = Y - X @ (X.T @ Y)
print(f"   |(I-P) Phi X| = {np.linalg.norm(Gr):.4e}  vs |Phi X| = {np.linalg.norm(Y):.4e}  (ratio {np.linalg.norm(Gr)/np.linalg.norm(Y):.3e}); "
      f"eig(X^T Phi X) = {np.round(np.linalg.eigvalsh((X.T@Y + Y.T@X)/2), 6)}")
