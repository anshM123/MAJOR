"""Exact sector values on the tight families, slack of CGSL_3(t) with DD and sitewise (Dc0) budgets."""
import sys, numpy as np
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import *
n = 3
for d in [2, 3]:
    print(f'===== d={d}')
    for name, (U, V) in families(d).items():
        g, BK, DD, lhs, Rs = report(U, V, n, d)
        s1 = [round(g[(j,)], 4) for j in range(3)]; s2 = [round(g[S], 4) for S in [(0,1),(0,2),(1,2)]]
        print(f'{name:9s} g1 {s1} g2 {s2} g3 {g[(0,1,2)]:.4f} | DD {DD:.4f} D^j {[round(BK[(j,)],4) for j in range(3)]} D^ABC {BK[(0,1,2)]:.4f}')
        for t in [2/3, 0.8, np.sqrt(3)/2, 1.0]:
            lhs = sum(t ** (len(S) - 1) * g[S] for S in g)
            Rs = sum(BK[(j,)] for j in range(3))
            print(f'     t={t:.4f}: sum={lhs:+.4f}  slack(DD)={lhs+2*DD:+.4f}  slack(site)={lhs+2*Rs:+.4f}')
