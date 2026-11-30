"""One-copy contractions at a pair-uniform copy s of a balanced minimiser.

If every pair (s, s') is uniform (rho_{ss'}^{ij} = delta_ij I/9), then C_u = 3 <u|Pi|u> is a strongly balanced
rank-two projector on M-1 copies for EVERY unit u (Lemma U).  Checks this, the range of r_{M-1}(C_u) over u, and the
exact basis identity (any C, any orthonormal basis u_a of copy s, t = 1/2)

    q_M(C) = sum_{a<b} q_M(P_ab C P_ab) - 1/2 sum_a q_{M-1}(<u_a|C|u_a>),     P_ab = projector onto span{u_a, u_b},

with q_M(P_ab C P_ab) = 3 E_{u perp v in span{u_a,u_b}} q_{M-1}(<u|C|v>) (thin-copy identity at t = 1/2).
usage: python one_copy.py M file.npy s
"""
import sys
import numpy as np
from scipy.optimize import minimize
from indlib import *

M = int(sys.argv[1]); X = np.load(sys.argv[2]); s = int(sys.argv[3]); N = M - 1
rng = np.random.default_rng(5)
qM = q_and_phiX(X, M)[0]
Ms = [mat(X[:, i], M, (s,))[0] for i in range(2)]      # 3 x 3^(M-1)


def Cu(u):
    L = np.stack([u @ Mx for Mx in Ms], 1)
    return L


def rC(u):
    u = u / np.linalg.norm(u)
    L = Cu(u)
    return q_psd(L, N) / fro2_LR(L, L)


defs = []
for _ in range(5):
    u = rng.normal(size=3); u /= np.linalg.norm(u)
    L = Cu(u)
    defs.append((strong_defect(proj_of(L), N), np.round(np.linalg.eigvalsh(L.T @ L), 6).tolist()))
print(f"M = {M}, copy {s}: r_M = {qM/2:.8f}")
print("   random u: (defect of P_u, Gram eigenvalues) =", defs)
vals = []
for sg in (1, -1):
    for _ in range(4):
        r = minimize(lambda v: sg * rC(v), rng.normal(size=3), method='BFGS')
        vals.append(sg * r.fun)
print(f"   r_(M-1)(C_u) over u: min {min(vals):.6f}, max {max(vals):.6f};  min/r_M = {min(vals)/(qM/2):.4f}")

# basis identity
U = np.linalg.qr(rng.normal(size=(3, 3)))[0]
L = X; P = X @ X.T
diag = sum(q_psd(Cu(U[:, a]), N) for a in range(3))
comp = 0.0
thin_avg = 0.0
for a in range(3):
    for b in range(a + 1, 3):
        Pab = np.outer(U[:, a], U[:, a]) + np.outer(U[:, b], U[:, b])
        PX = np.stack([apply_site(Pab, X[:, i], M, s) for i in range(2)], 1)
        qc = q_psd(PX, M); comp += qc
        # thin-copy average over orthonormal pairs (u, v) in span{u_a, u_b}: Haar on the circle
        acc = 0.0; K = 64
        for k in range(K):
            th = 2 * np.pi * (k + 0.5) / K
            for ph in (0.0,):
                u = np.cos(th) * U[:, a] + np.sin(th) * U[:, b]; v = -np.sin(th) * U[:, a] + np.cos(th) * U[:, b]
                Lu = np.stack([u @ Mx for Mx in Ms], 1); Lv = np.stack([v @ Mx for Mx in Ms], 1)
                acc += q_LR(Lu, Lv, N)
        thin_avg += 3 * acc / K
print(f"   identity: q_M = {qM:.10f};  sum_ab q_M(P_ab Pi P_ab) - diag/2 = {comp - diag/2:.10f}")
print(f"   sum_ab q_M(P_ab Pi P_ab) = {comp:.6f}  [3 x real-circle average of q_(M-1)(<u|Pi|v>): {thin_avg:.6f}]; "
      f"(1/2) sum_a q_(M-1)(<u_a|Pi|u_a>) = {diag/2:.6f}")
