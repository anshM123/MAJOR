import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import *
n = 3; d = 2
for nm, (U, V) in families(d).items():
    z, E0, E1 = zeta_np(U, V, n, d); BK, DD = budgets_np(U, V, n, d)
    dl = {S: abs(z[S]) - np.sqrt(max(E0[S] * E1[S], 0)) for S in z}
    site = sum(BK[(j,)] for j in range(3))
    out = []
    for t in [2/3, 0.75, 0.8, 0.866, 1]:
        sep = sum(t ** (len(S) - 1) * dl[S] for S in dl)
        ah = sum(t ** len(S) * abs(z[S]) for S in z) - np.sqrt(sum(t**len(S)*E0[S] for S in z) * sum(t**len(S)*E1[S] for S in z))
        out.append(f't={t:.3f} SEPslack {site - sep:+.3f} AHslack {t*site - ah:+.3f}')
    print(f'{nm:9s}', {S: round(v, 3) for S, v in dl.items()}); print('     ', ' | '.join(out))
