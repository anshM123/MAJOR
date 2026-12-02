import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from slib import *
rng = np.random.default_rng(1)
for r in [1, 2, 3, 5]:
    for t in range(3):
        P = rand_psi(r, rng)
        sB = sum(np.linalg.norm(tau(P, p))**2 for p in PL)
        Q = P.transpose(0, 2, 1)   # swap B and C roles
        sC = sum(np.linalg.norm(tau(Q, (c, c2)))**2 for c in range(r) for c2 in range(c+1, r)) if r > 1 else 0
        print(r, Tval(P), sB + sC, 'r=2 check tau_roof(LC)=C(LC)^2 <= sC:', (conc(Q, (0, 1))**2 if r == 2 else None), sC)
