"""Discriminant ratio rho = Q3^2/(4 Q2 Q4) in the entangled site-1=2 product family (fam_site2), and the sign of Q4.
F(t) >= 0 for all t  <=>  rho <= 1 (given Q2, Q4 > 0).  rho > 1 would be a counterexample to R >= mu."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from fam_site2 import unpack, Qs, norms, NX

rng = np.random.default_rng(7)
for m in [int(a) for a in sys.argv[1:]]:
    best = 0; minq4 = np.inf
    def f(x):
        Q2, Q3, Q4 = Qs(unpack(x, m), m)
        if Q4 <= 0:
            return -1e3
        return -Q3 ** 2 / (4 * Q2 * Q4)
    def g(x):
        par = unpack(x, m); Q2, Q3, Q4 = Qs(par, m); nw, nf = norms(par, m)
        return Q4 / (nw * nf)
    for st in range(6):
        x0 = rng.standard_normal(NX) * rng.choice([0.3, 0.7, 1.2])
        r = minimize(f, x0, method='BFGS', options={'maxiter': 300})
        best = max(best, -r.fun)
        r2 = minimize(g, x0, method='BFGS', options={'maxiter': 200})
        minq4 = min(minq4, r2.fun)
    print(f"m={m}: sup rho = {best:.5f} (1 - sup rho = {1-best:.2e});  min Q4/(mu |th|_w^2 |th|_F^2) = {minq4:.4g}", flush=True)
