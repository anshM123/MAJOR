"""Rank-one law-level LP, rescaled rows (w>=0 pattern law, P_k>=0 click law); prints LPmin / F_0 where F_0 = product value."""
import numpy as np, sys
from math import comb
from numpy.polynomial import polynomial as Pl
from scipy.optimize import linprog
def run(n, sig, M=2):
    L = np.array([Pl.polymul(Pl.polypow([2, 1], n-m), Pl.polypow([4, -1], m)) for m in range(n+1)]).T  # (k, m), times 3^n
    c = np.array([sum((-sig)**k*L[k, m] for k in range(M+1)) for m in range(n+1)])
    F0 = c[0]; c = c/F0
    A = -L/np.abs(L).max(1, keepdims=True)
    r = linprog(c, A_ub=A, b_ub=np.zeros(n+1), A_eq=np.ones((1, n+1)), b_eq=[1], bounds=[(0, None)]*(n+1), method='highs')
    return r.fun, r.x
sig = float(sys.argv[1])
for n in [int(x) for x in sys.argv[2].split(',')]:
    v, x = run(n, sig)
    print("sig=%.3f n=%d  LPmin/F0 = %.6g  support=%s" % (sig, n, v, [(m, round(w, 4)) for m, w in enumerate(x) if w > 1e-7]), flush=True)
