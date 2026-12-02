import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from core import *
rng = np.random.default_rng(3)
for (n, d) in [(3, 2), (3, 3), (4, 2)]:
    mx = -9; rk = 0; mx3 = -9
    for _ in range(200):
        U, V = frame_from(torch.tensor(rng.standard_normal(8 * d**n)), n, d); P = Pmats(U, V, n)
        top = tuple(range(n)); mx = max(mx, gval(P[top])); rk = max(rk, np.linalg.matrix_rank(P[top].numpy(), 1e-9))
        if n == 4: mx3 = max(mx3, sum(gval(P[S]) for S in P if len(S) == 3))
    print(f'n={n} d={d}: max g(P_top) over random = {mx:.4f}, max rank P_top = {rk}' + (f', max sum_{{|S|=3}} g = {mx3:.3f}' if n == 4 else ''))
