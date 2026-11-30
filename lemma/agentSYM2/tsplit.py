"""t_j split by the S_{n-j} irrep mu of the traced operator: w(lambda, mu, beta)."""
import numpy as np, sys, pickle, itertools
from fractions import Fraction
from symrange_full import MJ
from label_spectrum_lib import blocks, casgl
from transfer2 import nu_of
n = int(sys.argv[1])
B = {m: blocks(m) for m in range(1, n + 1)}
lamP = {}
for m in range(1, n):
    for (lam, cas), V in B[m].items():
        lamP.setdefault(m, {})
        lamP[m][lam] = lamP[m].get(lam, 0) + V @ V.T
res = {}
for (lam, cas), V in sorted(B[n].items()):
    v = V[:, 0]; nu = nu_of(lam, cas, n); beta = (-nu[2], -nu[1])
    row = {}
    for j in range(1, n):
        for J in [tuple(range(n - j, n))]:
            M = MJ(n, J); W = M @ V
            from math import comb
            for mu, P in lamP[n - j].items():
                val = comb(n, j) * float(np.trace(W.T @ P @ W)) / V.shape[1]
                if abs(val) > 1e-10: row[(j, mu)] = Fraction(val).limit_denominator(100000)
    res[(lam, beta)] = row
    print(lam, 'beta=', beta, {k: str(x) for k, x in row.items()})
pickle.dump(res, open(f'tsplit_n{n}.pkl', 'wb'))
