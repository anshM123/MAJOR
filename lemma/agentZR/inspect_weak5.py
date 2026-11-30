import numpy as np, itertools, sys
from zrlib import *
f = sys.argv[1]; N = int(sys.argv[2])
Xh = np.load(f)
for k in (1, 2):
    for K in itertools.combinations(range(N), k):
        ev = np.linalg.eigvalsh(margs(Xh, N, K))[::-1]
        print(K, "rank", int((ev > 1e-6).sum()), np.round(ev[:6], 4))
x, y = Xh[:, 0], Xh[:, 1]
for s in range(N):
    c = cross_marg(x, y, N, s)
    print("copy", s, "rho_x eig", np.round(np.linalg.eigvalsh(cross_marg(x, x, N, s)), 4), "|antisym cross|", round(np.linalg.norm(c - c.T), 4), "|sym cross|", round(np.linalg.norm(c + c.T), 4))
_, Y = fw_and_phi(Xh, N, weights_q(N))
print("block", np.round(Xh.T @ Y, 6))
