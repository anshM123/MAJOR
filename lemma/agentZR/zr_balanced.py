"""Minimise q_N(1/2, P) over real rank-two projectors with balanced range, by a penalty continuation.

mode 'strong': every vector of the range has one-copy marginal I/3  (penalty 3||Tr_s P||^2 - 2 >= 0 per copy,
               = sum of ||P E P||^2 over the 8 nontrivial Weyl operators E at copy s; zero iff strongly balanced)
mode 'weak'  : the projector has one-copy marginals (2/3) I  (penalty ||rho_s||^2 - 4/3 >= 0 per copy)
usage: python zr_balanced.py N mode nstarts seed [maxiter] [mu1,mu2,...]
"""
import sys, time
import numpy as np
from scipy.optimize import minimize
from zrlib import *

N, mode, nst, seed = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
maxit = int(sys.argv[5]) if len(sys.argv) > 5 else 3000
mus = [float(a) for a in sys.argv[6].split(',')] if len(sys.argv) > 6 else [3, 30, 300, 3000, 30000]
D = 3 ** N
rng = np.random.default_rng(seed)
wq = weights_q(N)


def weights_pen(mu):
    w = dict(wq)
    for s in range(N):
        if mode == 'strong':
            K = tuple(r for r in range(N) if r != s); w[K] = w[K] + 3 * mu
        else:
            w[(s,)] = w[(s,)] + mu
    return w


res_all = []
for st in range(nst):
    t0 = time.time()
    x = rng.normal(size=2 * D)
    for mu in mus:
        fun = make_objective(N, weights_pen(mu))
        r = minimize(fun, x, jac=True, method='L-BFGS-B', options={'maxiter': maxit, 'gtol': 1e-10, 'ftol': 1e-15})
        x = r.x
    Xh, _ = orth(x.reshape(D, 2))
    q, Y = fw_and_phi(Xh, N, wq)
    weak, strong = balance_residuals(Xh, N)
    grass = np.linalg.norm(Y - Xh @ (Xh.T @ Y))          # Grassmannian gradient /4
    blk = Xh.T @ Y                                       # 2x2 block X^T Phi(P) X (zero at an X2-critical zero)
    lm = local_min_eigs(Xh, N)
    print(f"N={N} {mode} start {st}: q_N = {q:.8f}  (q/||P||^2 = {q/2:.8f})  weak res {weak:.1e}  strong B1 {strong:.1e}  "
          f"min local eig {min(lm):.4f}  |grad_Grass| {grass:.1e}  eig(X^T Phi X) {np.round(np.linalg.eigvalsh((blk+blk.T)/2),5)}  "
          f"({time.time()-t0:.0f}s)", flush=True)
    feas = (strong < 1e-5) if mode == "strong" else (weak < 1e-4)
    if feas: res_all.append(q)
    else: print("   (infeasible end point, discarded)")
    np.save(f"bal_{mode}_N{N}_s{seed}_{st}.npy", Xh)
print(f"N={N} {mode}: min q_N over {nst} starts = {min(res_all):.8f}; all: {np.round(sorted(res_all), 6)}")
