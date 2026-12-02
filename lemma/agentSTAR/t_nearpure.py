import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from slib import *
rng = np.random.default_rng(3)
def maxV2(P, starts=5):
    best = -1
    for s in range(starts):
        o = minimize(lambda x: -V2e(P, x[:3]+1j*x[3:]), rng.standard_normal(6), method='BFGS', options={'gtol': 1e-12})
        best = max(best, -o.fun)
    return best
for eps in [1e-1, 1e-2, 1e-3]:
    gs = []
    for t in range(30):
        r = rng.integers(2, 7)
        psi = rand_psi(1, rng); D = rand_psi(r-1, rng)
        P = np.concatenate([np.sqrt(1-eps)*psi, np.sqrt(eps)*D], axis=2)
        L = lhs(P); v = maxV2(P); gs.append((v-L)/eps)
    print(eps, 'min gap/eps', min(gs), 'median', np.median(gs))
