"""Diagonal (commutative) sub-family of G_n-Lin in the magic basis:
t:[4]^n -> C with ANOVA components only for |A| = n-1 mod 2.  F = sum_S 2^|S| (sum_{I_S}|t| - 2 max_{I_S}|t|)."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
n = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
subs = [S for r in range(n+1) for S in itertools.combinations(range(n), r)]
C = np.eye(4) - 1/4         # mean-zero projector per site
J = np.ones((4,4))/4
def proj(t):
    out = np.zeros_like(t)
    for A in subs:
        if (len(A) - (n-1)) % 2: continue
        x = t
        for j in range(n):
            M = C if j in A else J
            x = np.moveaxis(np.tensordot(M, np.moveaxis(x, j, 0), axes=(1,0)), 0, j)
        out = out + x
    return out
def Fd(t):
    tot = 0
    for S in subs:
        sl = tuple(0 if j in S else slice(None) for j in range(n)); a = np.abs(t[sl]).ravel()
        tot += 2**len(S)*(a.sum() - 2*a.max())
    return tot
def obj(x):
    t = proj((x[:4**n] + 1j*x[4**n:]).reshape([4]*n)); m = np.abs(t).max()
    return Fd(t)/m if m > 0 else 0
best = 9
for st in range(int(sys.argv[3]) if len(sys.argv)>3 else 30):
    r = minimize(obj, rng.standard_normal(2*4**n), method='Powell', options={'maxiter':20000, 'xtol':1e-10, 'ftol':1e-12})
    best = min(best, r.fun)
print('n', n, 'min normalized diag F', best)
