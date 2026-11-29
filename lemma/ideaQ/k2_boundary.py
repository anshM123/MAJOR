# Boundary of R_2 (d=3, rank-2): for each t1 on a grid, largest t2 with min_C q/||C||^2 >= -tol (bisection).
import sys, numpy as np, json
sys.path.insert(0, '/home/user/MAJOR/lemma/ideaQ')
from qlib import *
TOL = 1e-9
m = Model(3, 2)
rng = np.random.default_rng(7)
def feas(t1, t2):
    return min_ratio(m, [t1, t2], r=2, restarts=40, rng=rng)
out = []
for t1 in np.round(np.arange(0, 1.0001, 0.1), 2):
    f0 = feas(t1, 0.0)
    if f0 < -TOL:
        out.append(dict(t1=float(t1), t2max=None, min_at_t2_0=float(f0)))
        print(f"t1={t1:.2f}: infeasible even at t2=0 (min ratio {f0:+.6f}, witness {witness_W([t1,0]):+.6f})", flush=True)
        continue
    if feas(t1, 1.0) >= -TOL:
        t2max = 1.0
    else:
        lo, hi = 0.0, 1.0
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if feas(t1, mid) >= -TOL: lo = mid
            else: hi = mid
        t2max = lo
    out.append(dict(t1=float(t1), t2max=float(t2max)))
    print(f"t1={t1:.2f}: t2max={t2max:.7f}  (min at t2max {feas(t1,t2max):+.2e})", flush=True)
json.dump(out, open('/home/user/MAJOR/lemma/ideaQ/k2_boundary.json', 'w'), indent=1)
