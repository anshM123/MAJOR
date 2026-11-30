"""Rank-one TB_M, law level.  For C = u v^dag the antisymmetric-site pattern A (|A| = m) has a law w >= 0 with
Fourier coefficients mu^(J) = t_J >= 0; given A, clicks are 'independent' with p = 1/3 (sym) or -1/3 (antisym):
E z^K = E_A (2+z)^{n-m} (4-z)^m / 3^n.   LP: min sum_m w_m F_m over symmetrised w >= 0, sum w = 1, mu^_j >= 0.
usage: python r1lp.py sig M nlist"""
import numpy as np, sys
from math import comb
from numpy.polynomial import polynomial as Pl
from scipy.optimize import linprog

def Fm(n, m, sig, M):
    p = Pl.polymul(Pl.polypow([2, 1], n-m), Pl.polypow([4, -1], m)) / 3.0**n
    return sum((-sig)**k * p[k] for k in range(min(M, n)+1))

def kraw(n, j, m):
    return sum((-1)**l*comb(m, l)*comb(n-m, j-l) for l in range(0, min(j, m)+1))

def solve(n, sig, M, fourier=True, clickpos=True):
    c = np.array([Fm(n, m, sig, M) for m in range(n+1)])
    Aeq = np.ones((1, n+1)); beq = [1.0]
    Aub = None; bub = None
    if fourier:
        Aub = -np.array([[kraw(n, j, m)/comb(n, j) for m in range(n+1)] for j in range(1, n+1)]); bub = np.zeros(n)
        if clickpos:   # click law P_k >= 0 (M_X >= 0)
            L = np.array([Pl.polymul(Pl.polypow([2, 1], n-m), Pl.polypow([4, -1], m))/3.0**n for m in range(n+1)]).T
            Aub = np.vstack([Aub, -L]); bub = np.concatenate([bub, np.zeros(n+1)])
    r = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=[(0, None)]*(n+1), method='highs')
    return r.fun, r.x

if __name__ == "__main__":
    sig = float(sys.argv[1]); M = int(sys.argv[2]); ns = [int(x) for x in sys.argv[3].split(',')]
    for n in ns:
        v, x = solve(n, sig, M)
        v0, _ = solve(n, sig, M, clickpos=False)
        print("n=%d sig=%.3f M=%d  LPmin(w>=0,mu^>=0,P_k>=0)=%.6f  [without P_k>=0: %.4f]  support=%s" % (
            n, sig, M, v, v0, [(m, round(w, 4)) for m, w in enumerate(x) if w > 1e-9]), flush=True)
