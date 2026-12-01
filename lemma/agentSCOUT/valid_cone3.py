"""(b) at n = 3: the cone of valid S_3-symmetric linear inequalities that vanish on the equality ray.
Normalised as  G_0 + 3 G_1 + x2 G_2 + x3 G_3 >= 0  (every such functional has this form up to scale).
Sharp s-family: (x2, x3) = (2tau+3, 2tau^2+2tau+3), tau = (1+s)/(1-s);  s=2/5 -> (23/3, 161/9); s=1/2 -> (9, 27).
We find the boundary of the valid region along rays from (7, 15) (tau = 2) by bisection; min via L-BFGS
with family seeds + random restarts (an optimiser miss would make the region look too large)."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
import numpy as np
from hull import support, Gvec
from fams import families
rng = np.random.default_rng(7); n = 3
seeds = list(families(n).values())
cache_C = []
def minval(x2, x3):
    lam = np.array([1, 3, x2, x3])
    # cheap pre-check on cached minimisers
    for C in cache_C:
        if lam@Gvec(C, n) < -1e-9: return lam@Gvec(C, n)
    val, C = support(lam, n, seeds, 2, rng)
    if val < -1e-7: cache_C.append(C)
    return val
c0 = np.array([7.0, 15.0])
print("min at tau=2 point:", minval(*c0), flush=True)
for ang in np.linspace(0, 2*np.pi, 17)[:-1]:
    d = np.array([np.cos(ang), np.sin(ang)])
    lo, hi = 0.0, 40.0
    if minval(*(c0+hi*d)) >= -1e-7:
        print(f"angle {ang:.3f}: valid up to radius >= {hi} (unbounded in this direction?)", flush=True); continue
    for _ in range(14):
        mid = (lo+hi)/2
        if minval(*(c0+mid*d)) >= -1e-7: lo = mid
        else: hi = mid
    b = c0+lo*d
    print(f"angle {ang:.3f}: boundary point (x2,x3) = ({b[0]:.4f}, {b[1]:.4f})", flush=True)
