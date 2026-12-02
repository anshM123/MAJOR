import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import *
n, d = 4, 2
for nm, (U, V) in families4(d).items():
    g = sectors_np(U, V, n, d); BK, DD = budgets_np(U, V, n, d)
    B1 = sum(BK[K] for K in BK if len(K) == 1); B3 = sum(BK[K] for K in BK if len(K) == 3)
    lev = [sum(g[S] for S in g if len(S) == r) for r in range(1, 5)]
    for t in [2/3, 0.75]:
        F = sum(t ** (r) * lev[r] for r in range(4))
        print(f'{nm:8s} t={t:.3f} levels {np.round(lev,4)} B1 {B1:.4f} B3 {B3:.4f} DD {DD:.3f}  F+2B1 {F+2*B1:+.4f}  b3* {(-(F+2*B1)/(2*B3) if B3>1e-9 else float("nan")):+.4f}')
