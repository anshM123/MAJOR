"""Rank-one law-level LP with row/column equilibration + exact rational verification of the primal point found.
variables w_m (pattern-size law), constraints: law P_k = sum_m w_m L[k,m]/3^n >= 0.  objective TB_2.
Exact check: repair by mixing with delta_0 and recompute TB exactly."""
import numpy as np, sys
from math import comb
from fractions import Fraction as Fr
from scipy.optimize import linprog
def Lint(n):
    L = [[0]*(n+1) for _ in range(n+1)]
    for m in range(n+1):
        for i in range(n-m+1):
            for l in range(m+1):
                L[i+l][m] += comb(n-m, i)*2**(n-m-i)*comb(m, l)*4**(m-l)*(-1)**l
    return L
def run(n, sig):
    Li = Lint(n); L = np.array(Li, dtype=float)
    g = [Fr(1), -sig, sig*sig]
    cfr = [sum(g[k]*Li[k][m] for k in range(3)) for m in range(n+1)]
    # equilibrate: column scale cs (w_m = om_m * cs_m), row scale rs
    cs = np.ones(n+1); rs = np.ones(n+1)
    for _ in range(30):
        B = np.abs(L*rs[:, None]*cs[None, :]); B[B == 0] = np.nan
        rs = rs/np.sqrt(np.nanmax(B, 1)*np.nanmin(B, 1))
        B = np.abs(L*rs[:, None]*cs[None, :]); B[B == 0] = np.nan
        cs = cs/np.sqrt(np.nanmax(B, 0)*np.nanmin(B, 0))
    A = -(L*rs[:, None]*cs[None, :]); c = np.array([float(x) for x in cfr])*cs
    c = c/np.abs(c).max()
    r = linprog(c, A_ub=A, b_ub=np.zeros(n+1), A_eq=cs[None, :], b_eq=[1], bounds=[(0, None)]*(n+1), method='highs')
    if r.x is None: return None
    w = r.x*cs; w = np.maximum(w, 0); w = w/w.sum()
    # exact
    W = [Fr(x).limit_denominator(10**15) for x in w]; s = sum(W); W = [x/s for x in W]
    def lawof(W): return [sum(W[m]*Li[k][m] for m in range(n+1)) for k in range(n+1)]
    P = lawof(W); P0 = lawof([Fr(1)]+[Fr(0)]*n); e = Fr(0)
    for a, b in zip(P, P0):
        if a < 0: e = max(e, (-a)/(b-a))
    W = [(1-e)*x for x in W]; W[0] += e; P = lawof(W)
    assert min(P) >= 0 and min(W) >= 0
    tb = sum(g[k]*P[k] for k in range(3))/3**n
    F0 = sum(g[k]*P0[k] for k in range(3))/3**n
    return float(tb), float(tb/F0), float(e), [(m, round(x, 4)) for m, x in enumerate(w) if x > 1e-6]
sig = Fr(sys.argv[1])
for n in [int(x) for x in sys.argv[2].split(',')]:
    out = run(n, sig)
    print("sig=%s n=%d exact feasible point: TB=%.4e  TB/F_product=%.4f  repair=%.1e  support=%s" % ((sig, n)+out) if out else "n=%d fail" % n, flush=True)
