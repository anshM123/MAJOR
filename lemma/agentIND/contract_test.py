"""Candidate two-copy contractions B_M -> rank-two operators on N = M - 2 copies, at (near-)minimisers.

For each pair (a, b) of copies and the plane X (orthonormal, real, strongly balanced on M copies):
  C_om = <om| Pi |om> (PSD, rank <= 2), its range projector P_om, and the non-Hermitian <om| Pi |om'>.
Reported (r = q / ||.||_F^2; r_M(Pi) = q_M/2):
  * Omega family om = vec(O)/sqrt3, O in O(3): min r_N(C), min balance defect of P_om;
  * general om in S^8: min r_N(C), min defect(P_om), min r_N(P_om), min r_N(<om|Pi|om'>);
  * at the defect-minimising om: the eigenvalue ratio of C and r_N(P_om).
usage: python contract_test.py M file.npy [nstarts] [maxpairs]
"""
import sys, itertools
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
from indlib import *

M = int(sys.argv[1]); X = np.load(sys.argv[2])
nst = int(sys.argv[3]) if len(sys.argv) > 3 else 6
maxpairs = int(sys.argv[4]) if len(sys.argv) > 4 else 99
N = M - 2
rng = np.random.default_rng(1)
qM, _ = q_and_phiX(X, M)
rM = qM / 2
print(f"M = {M}: q_M = {qM:.10f}, r_M = {rM:.10f}, defect {strong_defect(X, M):.1e}")

# baseline: defect of random planes on N copies
dr = [strong_defect(np.linalg.qr(rng.normal(size=(3 ** N, 2)))[0], N) for _ in range(20)]
print(f"   random-plane defect on N = {N}: median {np.median(dr):.3e}")


def unit(v):
    return v / np.linalg.norm(v)


def rC(om, Xb):
    L, _ = contract(Xb, om)
    return q_psd(L, N) / fro2_LR(L, L)


def defP(om, Xb):
    L, _ = contract(Xb, om)
    return strong_defect(proj_of(L), N)


def rP(om, Xb):
    L, _ = contract(Xb, om)
    return q_psd(proj_of(L), N) / 2


def rLR(v, Xb):
    om, omp = unit(v[:9]), unit(v[9:])
    L, R = contract(Xb, om, omp)
    return q_LR(L, R, N) / fro2_LR(L, R)


def omO(th, sgn):
    A = np.array([[0, th[0], th[1]], [-th[0], 0, th[2]], [-th[1], -th[2], 0]])
    O = expm(A) @ np.diag([sgn, 1, 1])
    return O.reshape(-1) / np.sqrt(3)


def best(fun, dim, Xb, mk=unit, n=nst):
    bv, bx = np.inf, None
    for _ in range(n):
        r = minimize(lambda v: fun(mk(v), Xb), rng.normal(size=dim), method='BFGS',
                     options={'gtol': 1e-9, 'maxiter': 400})
        if r.fun < bv:
            bv, bx = r.fun, mk(r.x)
    return bv, bx


import os
pairs = list(itertools.combinations(range(M), 2))[:maxpairs]
if os.environ.get('PAIRS'):
    pairs = [tuple(int(u) for u in p.split(',')) for p in os.environ['PAIRS'].split(';')]
rows = []
for (a, b) in pairs:
    Xb = pair_blocks(X, M, a, b)
    rho_pair = sum(Mx @ Mx.T for Mx in Xb) / 2
    ev = np.sort(np.linalg.eigvalsh(rho_pair))[::-1]
    # Omega family
    bO = (np.inf, None)
    bOd = (np.inf, None)
    for sgn in (1, -1):
        v1 = best(lambda om, Xb: rC(om, Xb), 3, Xb, mk=lambda th: omO(th, sgn))
        v2 = best(lambda om, Xb: defP(om, Xb), 3, Xb, mk=lambda th: omO(th, sgn))
        if v1[0] < bO[0]: bO = v1
        if v2[0] < bOd[0]: bOd = v2
    g1 = best(rC, 9, Xb)
    g2 = best(defP, 9, Xb)
    g3 = best(rP, 9, Xb)
    g4 = best(lambda v, Xb: rLR(v, Xb), 18, Xb, mk=lambda v: v)
    L, _ = contract(Xb, g2[1]); w = np.linalg.eigvalsh(L.T @ L)
    print(f" pair ({a},{b}): pair-marginal spec {np.round(ev[:4], 4)}..; "
          f"Omega: min r_N(C) {bO[0]:.5f}, min defect {bOd[0]:.3e} | general: min r_N(C) {g1[0]:.5f} "
          f"[ratio to r_M {g1[0]/rM:.3f}], min defect {g2[0]:.3e} (eig ratio {w[0]/w[1]:.3f}, r_N(P) {rP(g2[1], Xb):.5f}), "
          f"min r_N(P_om) {g3[0]:.5f} (defect {defP(g3[1], Xb):.2e}), min r_N(<om|Pi|om'>) {g4[0]:.5f}", flush=True)
    rows.append((bO[0], bOd[0], g1[0], g2[0], g3[0], g4[0]))
rows = np.array(rows)
print(f"SUMMARY M={M} r_M={rM:.6f}: over pairs  min r_N(C_om) = {rows[:,2].min():.5f} (ratio {rows[:,2].min()/rM:.3f}); "
      f"min defect (general om) = {rows[:,3].min():.3e}; min defect (Omega) = {rows[:,1].min():.3e}; "
      f"min r_N(P_om) = {rows[:,4].min():.5f}; min nonHerm = {rows[:,5].min():.5f}")
