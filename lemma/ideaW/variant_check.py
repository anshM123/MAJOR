"""Side check: does the failure persist if rho_i is built from C C^dag (and C^dag C) instead of P_ran?"""
import numpy as np
from core import *
rng = np.random.default_rng(12345)
for k, N in ((2, 200), (3, 100)):
    ok = 0; worst = -np.inf
    for s in range(N):
        F, A = rand_FA(k, rng); C = F @ A.conj().T
        r0 = r_val(C, k); rs = []
        for i in range(k):
            P, _ = top2proj(reduced(C @ C.conj().T, k, i)); Q, _ = top2proj(reduced(C.conj().T @ C, k, i))
            rs.append(r_val(embed(P, k, i) @ C @ embed(Q, k, i), k))
        D = min(rs) - r0; ok += D <= 1e-9; worst = max(worst, D)
    print('variant CCdag', k, ok / N, worst)
