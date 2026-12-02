"""Classical relaxation of SL_t.  X = |T| under the cross pattern distribution q (support {0..K}).
Claim (to prove): for t <= 1/sqrt2 and every distribution p on {0..K} with P(X odd) <= 1/2,
   L := ((1-t)/t) (E(1+2t)^X - 1)  >=  R := 1 - max(P(X=0), sqrt(max(0, 1 - E X))).
Reports min (L - R) over random + optimised distributions."""
import numpy as np
from scipy.optimize import minimize
def LR(p, t):
    k = np.arange(len(p)); L = (1 - t) / t * (np.dot(p, (1 + 2 * t) ** k) - 1)
    R = 1 - max(p[0], np.sqrt(max(0.0, 1 - np.dot(p, k)))); return L - R
def proj(y, K):
    p = np.exp(y - y.max()); p /= p.sum()
    odd = p[1::2].sum()
    if odd > 0.5:   # rescale odd mass to 1/2
        p[1::2] *= 0.5 / odd; ev = p[0::2].sum(); p[0::2] *= 0.5 / ev
    return p
rng = np.random.default_rng(0)
for t in [0.5, 2 / 3, 0.70, 1 / np.sqrt(2), 0.71, 0.72]:
    for K in [2, 3, 6]:
        best = (9, None)
        for s in range(300):
            y0 = rng.standard_normal(K + 1) * 3
            r = minimize(lambda y: LR(proj(y, K), t), y0, method='Nelder-Mead', options={'maxiter': 4000, 'xatol': 1e-10, 'fatol': 1e-13})
            if r.fun < best[0]: best = (r.fun, proj(r.x, K))
        print(f't={t:.4f} K={K}: min(L-R) = {best[0]:+.3e} at p = {np.round(best[1], 4)}')
