"""Margin absorption: T_S F^n = sum over E/Q choices on non-S copies. Compute lambda_min(TF^s x W^k)
and the crude bound sum_k C(m,k) 3^{-k} c_{s,k} w^{m-k}, w=1/6 (c>=0) or 1/4 (c<0)."""
import numpy as np
from math import comb
from lib import *
rng = np.random.default_rng(7)
c = {}
for s in [1, 2]:
    for k in range(0, 5 - s):
        maps = [TF]*s + [W]*k
        st = 12 if 3**(s+k) <= 81 else 4
        v, x, y = altmin(maps, rng, starts=st, iters=500)
        c[(s,k)] = v
        print(f"lambda_min(TF^{s} x W^{k}) = {v:.6e}", flush=True)
for s in [1,2]:
    ks = [k for (ss,k) in c if ss==s]
    for m in range(1, max(ks)+1):
        b = 0
        for k in range(0, m+1):
            ck = c[(s,k)]
            w = 1/6 if ck >= -1e-12 else 1/4
            b += comb(m,k) * 3.0**(-k) * ck * w**(m-k)
        print(f"s={s}, m={m} (n={s+m}): crude bound {b:.4e}  vs target {6.0**-(s+m):.4e}")
