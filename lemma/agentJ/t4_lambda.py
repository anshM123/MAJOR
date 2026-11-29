"""lambda-interval: P_lam = (c2 - c0/6) + lam*c1 >= 0 (last-site weights (-1/2, lam, 1)), n old sites."""
import numpy as np, sys
from jlib import *
rng = np.random.default_rng(3)
n = int(sys.argv[1]); N = n + 1
def ok(lam):
    return min_wedge(N, [WB] * n + [(-0.5, lam, 1.0)], rng, starts=5 if n < 3 else 3)[0] >= -1e-9
for side, (a, b) in [('upper', (1.0, 40.0)), ('lower', (-40.0, 1.0))]:
    lo, hi = a, b
    if side == 'upper':
        if ok(hi): print(n, 'upper > ', hi); continue
        for it in range(25):
            m = (lo + hi) / 2
            if ok(m): lo = m
            else: hi = m
        print(f'n={n} lambda_+ = {lo:.6f}', flush=True)
    else:
        if ok(lo): print(n, 'lower < ', lo); continue
        for it in range(25):
            m = (lo + hi) / 2
            if ok(m): hi = m
            else: lo = m
        print(f'n={n} lambda_- = {hi:.6f}', flush=True)
