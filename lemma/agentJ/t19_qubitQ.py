"""For z in (C^2)^{(x)N} (embedded in qutrits), compare Q_N(z) with bilinear marginals b_K = ||Tr_{K^c}(z z^T)||^2."""
import numpy as np, itertools
from jlib import Qdef
rng = np.random.default_rng(0)
for N in [2, 3, 4]:
    rows, vals = [], []
    for t in range(40):
        z2 = rng.standard_normal(2 ** N) + 1j * rng.standard_normal(2 ** N)
        # isotropize
        u, v = z2.real, z2.imag; G = np.array([[u@u, u@v], [u@v, v@v]]); w, U = np.linalg.eigh(G); Gm = U @ np.diag(w**-0.5) @ U.T
        z2 = (Gm[0,0]*u + Gm[0,1]*v) + 1j*(Gm[1,0]*u + Gm[1,1]*v); z2 /= np.linalg.norm(z2)
        T2 = z2.reshape((2,) * N); T3 = np.zeros((3,) * N, complex); T3[(slice(0, 2),) * N] = T2
        q = Qdef(T3.ravel(), N)
        feats = []
        for r in range(1, N):
            for K in itertools.combinations(range(N), r):
                Kc = [s for s in range(N) if s not in K]
                M = np.transpose(T2, list(K) + Kc).reshape(2 ** r, -1)
                feats.append(np.linalg.norm(M @ M.T) ** 2)
        # group by |K|
        g = [sum(f for (K, f) in zip([K for r in range(1, N) for K in itertools.combinations(range(N), r)], feats) if len(K) == r) for r in range(1, N)]
        rows.append(g); vals.append(q)
    A = np.array(rows); b = np.array(vals)
    coef, res, rk, sv = np.linalg.lstsq(A, b, rcond=None)
    print(N, 'fit Q = sum_r c_r * sum_{|K|=r} ||Tr_{K^c} zz^T||^2 :', np.round(coef, 6), 'resid', np.linalg.norm(A @ coef - b))
