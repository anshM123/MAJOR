import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize_scalar
from fam_F import Qs
for m in (100, 200, 400, 800):
    f = lambda e: -np.log(abs(Qs(e, 0, m)[1]) / (Qs(e, 0, m)[0] * np.sqrt(Qs(e, 0, m)[3])))
    res = minimize_scalar(f, bounds=(0.05, 3), method='bounded')
    e = res.x; Q2, Q3, Q4, nF, nW = Qs(e, 0, m)
    print(f"m={m}: sup_eps kappa3_F = {np.exp(-res.fun):.4g} at eps={e:.4f}; log(kappa)/m = {-res.fun/m:.5f}; Q3^2/(4Q2Q4) = {Q3**2/(4*Q2*Q4):.3g}")
