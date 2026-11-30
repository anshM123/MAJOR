# Template lemma (L): for u ⊥ u', v ⊥ v' unit, Re B(u v^dag, u' v'^dag) <= 1, B = S1 - S2 bilinear.
import sys, itertools, numpy as np
from scipy.optimize import minimize
from bil import Bval
n, d, starts = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); D = d**n
k = {J: (1.0 if len(J) == 1 else -1.0) for r in (1, 2) for J in itertools.combinations(range(n), r)}
def orth(p, q):
    p = p/np.linalg.norm(p); q = q - np.vdot(p, q)*p; return p, q/np.linalg.norm(q)
def f(z):
    v = [(z[2*i*D:(2*i+1)*D] + 1j*z[(2*i+1)*D:(2*i+2)*D]) for i in range(4)]
    u, u2 = orth(v[0], v[1]); w, w2 = orth(v[2], v[3])
    return -Bval(np.outer(u, w.conj()), np.outer(u2, w2.conj()), k, n, d).real
rng = np.random.default_rng(2); best = -9
for s in range(starts):
    r = minimize(f, rng.standard_normal(8*D), method='L-BFGS-B', options={'maxiter':4000})
    best = max(best, -r.fun)
print(f"(L) n={n} d={d}: sup Re B over SVD-orthogonal rank-one pairs = {best:.6f}", flush=True)
