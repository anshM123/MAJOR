import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from fam_site2 import *

def kap(x, m, which):
    par = unpack(x, m)
    Q2, Q3, Q4 = Qs(par, m)
    nw, nf = norms(par, m)
    if which == 'w':
        return -abs(Q3) / (nw * np.sqrt(nf))
    return -abs(Q3) / (Q2 * np.sqrt(nf))

rng = np.random.default_rng(1)
ms = [int(a) for a in sys.argv[1:]] or [1, 2, 3, 5, 8, 12, 20, 30]
for m in ms:
    res = {}
    for which in ('w', 'Q'):
        best = 0; bx = None
        for st in range(8):
            x0 = rng.standard_normal(NX) * rng.choice([0.2, 0.5, 1.0])
            rr = minimize(kap, x0, args=(m, which), method='Nelder-Mead' if False else 'BFGS', options={'maxiter': 300})
            if -rr.fun > best:
                best = -rr.fun; bx = rr.x
        res[which] = (best, bx)
    par = unpack(res['Q'][1], m)
    print(f"m={m:3d} n={m+1:3d}: sup|Q3|/(mu|th|_w^2|th|_F) = {res['w'][0]:.4f}   sup|Q3|/(Q2|th|_F) = {res['Q'][0]:.4f}", flush=True)
