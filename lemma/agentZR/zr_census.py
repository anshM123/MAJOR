"""Census of zeros of q_N(1/2, .) on real rank-two orthogonal projectors (odd N), from random starts.
For each end point: value, local spectra of the one-copy marginals of the range (thin = an eigenvalue 0 at some copy),
Grassmannian criticality |(I - P) Phi(P) X| and the 2 x 2 block X^T Phi(P) X (both vanish at an X2-critical zero:
Phi(P) P = 0), and the operator-Schmidt rank of P across single-copy cuts.
usage: python zr_census.py N nstarts seed
"""
import sys, time
import numpy as np
from scipy.optimize import minimize
from zrlib import *

N, nst, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
D = 3 ** N
w = weights_q(N)
fun = make_objective(N, w)
rng = np.random.default_rng(seed)
for st in range(nst):
    t0 = time.time()
    x = rng.normal(size=2 * D)
    r = minimize(fun, x, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-13, 'ftol': 1e-16})
    Xh, _ = orth(r.x.reshape(D, 2))
    q, Y = fw_and_phi(Xh, N, w)
    grass = np.linalg.norm(Y - Xh @ (Xh.T @ Y))
    blk = Xh.T @ Y
    spec = [np.linalg.eigvalsh(margs(Xh, N, (s,))) for s in range(N)]
    nthin = sum(1 for sp in spec if sp[0] < 1e-6)
    print(f"N={N} start {st}: q = {q:.3e}  thin copies {nthin}  local spectra {[[round(float(v), 4) for v in sp] for sp in spec]}  "
          f"|grad_Grass| {grass:.1e}  |X^T Phi X| {np.abs(blk).max():.1e}  ({time.time()-t0:.0f}s)", flush=True)
    np.save(f"census_N{N}_s{seed}_{st}.npy", Xh)
