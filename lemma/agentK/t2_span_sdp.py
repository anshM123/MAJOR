"""Finite (n-independent) test: is Lambda_g in cone{Re cc^dag : rank c <= 2} + {Y : Y^Gamma PSD} + (sym annihilators)?
Dual: minimise Tr(G Lam_2) over 16x16 real sym G with F-symmetry, G^Gamma PSD, c^dag G c >= 0 (rank-2 c), Tr(G E) = -1.
delta = optimum  =>  L_g holds for all n for g <= 2 + delta (given EP_n in complex rank-2 form)."""
import numpy as np, cvxpy as cp, sys
from scipy.optimize import minimize
import klib

k = int(sys.argv[1]) if len(sys.argv) > 1 else 4  # number of span vectors
rng = np.random.default_rng(1)
D = k * k
idx = lambda i, j: i * k + j
c1, c2, c3 = klib.lam_terms()
Lam2 = klib.Lam(2.0); Ee = 0.25 * np.outer(c3.ravel(), c3.ravel())


def oracle(G, starts=20):
    def f(p):
        U = (p[:2 * k] + 1j * p[2 * k:4 * k]).reshape(k, 2); V = (p[4 * k:6 * k] + 1j * p[6 * k:]).reshape(k, 2)
        c = (U @ V.T).ravel(); nc = np.vdot(c, c).real
        val = np.vdot(c, G @ c).real / nc
        return val
    best = (np.inf, None)
    for s in range(starts):
        r = minimize(f, rng.standard_normal(8 * k), method='BFGS', options={'gtol': 1e-10})
        if r.fun < best[0]:
            p = r.x; U = (p[:2 * k] + 1j * p[2 * k:4 * k]).reshape(k, 2); V = (p[4 * k:6 * k] + 1j * p[6 * k:]).reshape(k, 2)
            c = (U @ V.T).ravel(); best = (r.fun, c / np.linalg.norm(c))
    return best


Gv = cp.Variable((D, D), symmetric=True)
cons = []
for i in range(k):
    for j in range(k):
        for a in range(k):
            for b in range(k):
                if (i, j, a, b) < (j, i, b, a):
                    cons.append(Gv[idx(i, j), idx(a, b)] == Gv[idx(j, i), idx(b, a)])
# Gamma: GG[(i l),(a j)] = G[(i j),(a l)]
perm = np.zeros((D * D,), dtype=int)
rows = []
GG = cp.reshape(Gv, (D * D,), order='C')
P = np.zeros((D * D, D * D))
for i in range(k):
    for j in range(k):
        for a in range(k):
            for l in range(k):
                P[idx(i, l) * D + idx(a, j), idx(i, j) * D + idx(a, l)] = 1
GGam = cp.reshape(P @ GG, (D, D), order='C')
cons.append((GGam + GGam.T) / 2 >> 0)
gfix = float(sys.argv[2]) if len(sys.argv) > 2 else 2.5
cons.append(cp.trace(GGam) == 1)
cuts = []
for t in range(300):
    U = rng.standard_normal((k, 2)) + 1j * rng.standard_normal((k, 2)); V = rng.standard_normal((k, 2)) + 1j * rng.standard_normal((k, 2))
    c = (U @ V.T).ravel(); cuts.append(np.real(np.outer(c.conj(), c)))
# product contractions of the plane structure too
for it in range(400):
    allc = cons + [cp.trace(Gv @ M) >= 0 for M in cuts]
    prob = cp.Problem(cp.Minimize(cp.trace(Gv @ klib.Lam(gfix))), allc)
    prob.solve(solver='CLARABEL')
    G = Gv.value
    v, c = oracle(G)
    print(f'it {it}: obj = {prob.value:.6f}  most violated rank-2 cut = {v:.3e}  ncuts={len(cuts)}', flush=True)
    if v > -1e-7:
        break
    for s in range(5):
        v2, c2_ = oracle(G, starts=4)
        if v2 < 0: cuts.append(np.real(np.outer(c2_.conj(), c2_)))
    cuts.append(np.real(np.outer(c.conj(), c)))
np.save('t2_G.npy', G)
print('eig G:', np.round(np.linalg.eigvalsh(G), 5))
