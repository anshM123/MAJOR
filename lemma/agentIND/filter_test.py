"""Can a local contraction W = <om|_pair (x) A_{s_1} (x) ... (x) A_{s_N} (A_s in GL(3)) map the range of a balanced
minimiser Pi on M copies onto a strongly balanced plane on N = M - 2 copies?  Minimise the strong-balance defect of
the projector onto W(ran Pi) over (om, A_s), from several starts, for every pair.  Also reports q_N/2 there.
usage: python filter_test.py M file.npy [nstarts]
"""
import sys, itertools
import numpy as np
from scipy.optimize import minimize
from indlib import *

M = int(sys.argv[1]); X = np.load(sys.argv[2]); nst = int(sys.argv[3]) if len(sys.argv) > 3 else 4
N = M - 2
rng = np.random.default_rng(7)
qM = q_and_phiX(X, M)[0]
print(f"M = {M}: r_M = {qM/2:.6f}")


def apply_local(v, As):
    T = v.reshape([3] * N)
    for s, A in enumerate(As):
        T = np.moveaxis(np.tensordot(A, T, axes=([1], [s])), 0, s)
    return T.reshape(-1)


def plane(par, Xb):
    om = par[:9] / np.linalg.norm(par[:9])
    As = [par[9 + 9 * s: 18 + 9 * s].reshape(3, 3) for s in range(N)]
    L, _ = contract(Xb, om)
    L = np.stack([apply_local(L[:, i], As) for i in range(2)], 1)
    return proj_of(L)


for (a, b) in itertools.combinations(range(M), 2):
    Xb = pair_blocks(X, M, a, b)
    best = (np.inf, None)
    for st in range(nst):
        p0 = np.concatenate([rng.normal(size=9)] + [np.eye(3).reshape(-1) + 0.3 * rng.normal(size=9) for _ in range(N)])
        r = minimize(lambda p: strong_defect(plane(p, Xb), N), p0, method='BFGS', options={'gtol': 1e-10, 'maxiter': 3000})
        if r.fun < best[0]:
            best = (r.fun, r.x)
    P = plane(best[1], Xb)
    conds = [np.linalg.cond(best[1][9 + 9 * s: 18 + 9 * s].reshape(3, 3)) for s in range(N)]
    print(f" pair ({a},{b}): min defect over (om, A_s) = {best[0]:.3e}; there r_N(P) = {q_psd(P, N)/2:.5f}; "
          f"cond(A_s) = {np.round(conds, 2)}", flush=True)
