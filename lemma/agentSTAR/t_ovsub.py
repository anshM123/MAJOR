import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, glob
from scipy.optimize import minimize
from slib import *
rng = np.random.default_rng(2)
def maxf(fun, P, starts=6):
    best = -1
    for s in range(starts):
        o = minimize(lambda x: -fun(P, x[:3]+1j*x[3:]), rng.standard_normal(6), method='Nelder-Mead', options={'maxiter': 3000, 'xatol': 1e-10, 'fatol': 1e-13})
        best = max(best, -o.fun)
    return best
files = sorted(glob.glob('../agentCCKW/adv3_2_*.npy')) + sorted(glob.glob('../agentCCKW/adv1_3_A_*.npy'))
for f in files:
    P = psi_of_sigma(np.load(f)); L = lhs(P); v2 = maxf(V2e, P); w = maxf(OVsub, P)
    print(f'{os.path.basename(f):18s} r={P.shape[2]} sumC2 {L:.6f}  V2 {v2:.6f}  OVsub {w:.6f}  ratios {L/v2:.5f} {L/w:.5f}')
