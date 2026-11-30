"""Exact sign scan of gamma_{n,k}(s) (d = 3 and d = 2) for the bosonic q-form; prints negative entries and min_k."""
import sys
from fractions import Fraction as Fr
from sym_core import gamma
N = int(sys.argv[1])
for s in (Fr(2, 5), Fr(1, 2), Fr(9, 20), Fr(3, 7)):
    for d in (3, 2):
        negs = []
        for n in range(1, N + 1):
            g = [gamma(n, k, s, d) for k in range(n + 1)]
            for k in range(n + 1):
                if g[k] < 0: negs.append((n, k, float(g[k])))
        last = max([x[0] for x in negs], default=None)
        print(f"s={s} d={d}: #negative gamma_(n,k), 1<=n<={N}: {len(negs)}; largest n with a negative entry: {last}; "
              f"first few: {negs[:8]}")
s = Fr(2, 5)
for n in [1, 2, 3, 4, 5, 6, 8, 10, 20, 40, 80]:
    g = [gamma(n, k, s, 3) for k in range(n + 1)]
    kmin = min(range(n + 1), key=lambda k: g[k])
    print(f"s=2/5 d=3 n={n}: min_k gamma = {float(g[kmin]):.6e} at k={kmin};  0.6^n={0.6**n:.3e}  "
          f"gamma_n0*... ratio min/0.6^n = {float(g[kmin])/0.6**n:.4e}")
