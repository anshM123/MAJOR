import numpy as np, itertools
from zrlib import *
Xh = np.load('bal_weak_N3_s2_0.npy'); N = 3
print("one-copy marg spectra", [np.round(np.linalg.eigvalsh(margs(Xh, N, (s,))), 4) for s in range(N)])
print("two-copy marg spectra", [np.round(np.linalg.eigvalsh(margs(Xh, N, K)), 4) for K in itertools.combinations(range(3), 2)])
x, y = Xh[:, 0], Xh[:, 1]
for s in range(N):
    print("copy", s, "rho_x", np.round(np.linalg.eigvalsh(cross_marg(x, x, N, s)), 4), "cross antisym norm",
          np.round(np.linalg.norm(cross_marg(x, y, N, s) - cross_marg(y, x, N, s)), 4), "sym", np.round(np.linalg.norm(cross_marg(x, y, N, s) + cross_marg(y, x, N, s)), 4))
# purity profile
for K in subsets(N):
    rho = margs(Xh, N, K) if len(K) > 0 else None
