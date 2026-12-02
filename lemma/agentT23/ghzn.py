"""Direct check of Proposition 5 for GHZ_n up to n=10 (basis-state frames: P_S is a product over sites)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools
from lib import gval
def site_op(x, y, xp, yp, inS):   # <x y|(1-F)^{inS}|x' y'>
    v = float(x == xp and y == yp)
    return v - float(x == yp and y == xp) if inS else v
for n in [3, 5, 8, 9, 10]:
    U = ['0' * n, '1' * n]; t = 2 / 3; F = 0.0
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            P = np.zeros((4, 4))
            for a, (k, l) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
                for b, (kp, lp) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
                    P[a, b] = np.prod([site_op(U[k][j], U[l][j], U[kp][j], U[lp][j], j in S) for j in range(n)])
            F += t ** (r - 1) * gval(P.astype(complex))
    # D^K: 2 <u0 u1|Pi_K|u0 u1> = 2 prod_j <01|P^{a or s}|01> = 2 * 2^-n
    Bsite = n * 2 * 2.0 ** (-n)
    print(f'n={n}: F(2/3) = {F:+.6f} (formula {-2*t**(n-1):+.6f}),  F + 2 B_site = {F + 2*Bsite:+.6f}')
