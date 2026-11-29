import numpy as np, sys
from scipy.optimize import minimize
from merge_lp import *
n = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
C, RM, RN, m, obj = build(n)
_, res = solve(n); p = res.x
npar = 18 * (n - 2) + 54
for sign in [-1, 1]:
    vals = []
    for r in range(40):
        f = lambda x: cut_row(x, n, sign, C, RN) @ p
        sol = minimize(f, rng.standard_normal(npar), method='BFGS', options={'maxiter': 1000})
        vals.append(sol.fun)
    print('sign', sign, 'min cut value over 40 local searches', min(vals), 'median', np.median(vals))
