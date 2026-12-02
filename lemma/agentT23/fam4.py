import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import *
for d in [2, 3]:
    for nm in ['F4', 'F4psi', 'F1', 'F2']:
        U, V = families(d)[nm]
        g, BK, DD, lhs, Rs = report(U, V, 3, d)
        print(d, nm, {S: round(v, 4) for S, v in g.items()}, {K: round(v, 4) for K, v in BK.items()}, round(DD, 4))
