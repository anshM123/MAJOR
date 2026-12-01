"""Numerical sanity checks for Lemma F (rank-one spectator block family), random and adversarial-ish:
 (i)  q_m(|p><q|) / r^m = <p (x) q| (x)_j (5/3 - 2/3 F_j) |p (x) q>      (p, q unit)
 (ii) sigma - 1 >= (4/3)(1 - P(p,q)),  P(p,q) = <p (x) q| Pi_S^{(x)m} |p (x) q> = 2^-m sum_J Tr(rho^p_J rho^q_J)
 (iii) 1 - beta^2 <= (4140/11)(1 - P(p,q)),  beta = max_c |<c|p><c|q>| over unit product c
 and the final bound sigma - 1 >= (11/3105)(1 - beta^2)."""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from tube_gen import apply_W, nearest

rng = np.random.default_rng(5)
worst = [np.inf, np.inf, np.inf]
for m in (1, 2, 3, 4):
    dims = [3] * m; D = 3 ** m
    for trial in range(60):
        kind = trial % 3
        p = rng.standard_normal(D) + 1j * rng.standard_normal(D)
        q = rng.standard_normal(D) + 1j * rng.standard_normal(D)
        if kind >= 1:  # near-product
            e0 = np.zeros(D); e0[0] = 1
            sc = 10 ** rng.uniform(-3, 0) if kind == 1 else 0.05
            p = e0 + sc * p / np.linalg.norm(p); q = e0 + sc * q / np.linalg.norm(q)
        p /= np.linalg.norm(p); q /= np.linalg.norm(q)
        Y = np.outer(p, q.conj())
        sig = np.real(np.vdot(Y, apply_W(Y, dims))) / 0.6 ** m
        # direct product-of-swaps formula
        psi = np.kron(p, q).reshape([3] * (2 * m))
        X = psi.copy()
        for j in range(m):
            X = (5 / 3) * X - (2 / 3) * np.swapaxes(X, j, m + j)
        sig2 = np.real(np.vdot(psi.ravel(), X.ravel()))
        assert abs(sig - sig2) < 1e-10, (sig, sig2)
        Ps = psi.copy()
        for j in range(m):
            Ps = (Ps + np.swapaxes(Ps, j, m + j)) / 2
        P = np.real(np.vdot(psi.ravel(), Ps.ravel()))
        d2, cp = nearest(Y, dims, None, sweeps=300, sites='none')
        worst[0] = min(worst[0], (sig - 1) - (4 / 3) * (1 - P))
        if 1 - P > 1e-14:
            worst[1] = min(worst[1], (4140 / 11) - d2 / (1 - P))
        worst[2] = min(worst[2], (sig - 1) - (11 / 3105) * d2)
    print(f"m={m}: min[(sigma-1) - (4/3)(1-P)] = {worst[0]:.3e}; min[4140/11 - (1-beta^2)/(1-P)] = {worst[1]:.3e}; min[(sigma-1) - (11/3105) d^2] = {worst[2]:.3e}")
