"""Dual certificate of the symmetrised qubit LP (lpfam.py) at small n: which family cuts / positivity rows are active.
usage: lpdual.py n nsamples which"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
which = sys.argv[3] if len(sys.argv) > 3 else 'T1'
sys.argv = sys.argv[:3]
from lpfam import *
from scipy.optimize import linprog
Aeq, beq, Aub, bub = base_constraints(); oT1, oMON, P = objectives(); nb = len(Aub)
TYN = np.array([Ntype[k] for k in idx]); F = families(ns)
for f in F: Aub.append(f/TYN); bub.append(1)
obj = oT1 if which == 'T1' else oMON
r = linprog(obj, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=[(0, None)]*nv, method='highs')
print('LP value', r.fun)
y = -r.ineqlin.marginals
print('active base rows:', [(i, round(y[i], 5)) for i in range(nb) if y[i] > 1e-9])
for j in range(nb, len(Aub)):
    if y[j] > 1e-9:
        f = F[j-nb]; print('family cut weight', round(y[j], 5), {k: int(f[i]) for k, i in idx.items() if f[i]})
print('eq duals', np.round(r.eqlin.marginals, 5))
print('reduced costs (bounds)', {k: round(r.lower.marginals[i], 5) for k, i in idx.items()})
