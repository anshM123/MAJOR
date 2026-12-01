import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
from t_TN_rank import obj
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(3)
n = 2
for k, ts in ((3, (0.40, 0.42, 0.44, 0.46)), (4, (1/3, 0.35, 0.37, 0.40)), (5, (0.25, 0.2857, 0.30, 1/3))):
    for t in ts:
        best = np.inf
        for trial in range(8):
            x0 = rng.standard_normal(4*9*k)
            res = minimize(obj, x0, args=(n, k, t), jac=True, method='L-BFGS-B', options=dict(maxiter=4000))
            best = min(best, res.fun)
        print(f"n=2 rank<={k} t={t:.4f}: min TN slack = {best:+.6f}", flush=True)
