# k=3 slices t1=t2=s: largest t3 with min rank-2 ratio >= 0 (bisection). Compare with k=2 prediction (boundary t=1/2)
# and with the witness formula.
import sys, numpy as np, json
sys.path.insert(0, '/home/user/MAJOR/lemma/ideaQ')
from qlib import *
TOL = 1e-9
m = Model(3, 3)
rng = np.random.default_rng(11)
def feas(s, t3):
    return min_ratio(m, [s, s, t3], r=2, restarts=25, rng=rng)
out = []
for s in np.round(np.arange(0, 1.0001, 0.1), 2):
    if feas(s, 0.0) < -TOL:
        print(f"s={s:.2f}: infeasible even at t3=0 (min {feas(s,0):+.6f}, witness {witness_W([s,s,0]):+.6f})", flush=True)
        out.append(dict(s=float(s), t3max=None)); continue
    if feas(s, 1.0) >= -TOL:
        t3 = 1.0
    else:
        lo, hi = 0.0, 1.0
        for _ in range(26):
            mid = 0.5 * (lo + hi)
            if feas(s, mid) >= -TOL: lo = mid
            else: hi = mid
        t3 = lo
    # k=2 prediction for (s,s): boundary of R_2 at t1=s is t2=1/2 for s<=1/2, empty beyond.
    pred = 0.5 if s <= 0.5 else None
    print(f"s={s:.2f}: t3max={t3:.7f}  (k=2 box prediction {pred})  W-formula t3max: {0.5 if s<=0.5 else 'none'}", flush=True)
    out.append(dict(s=float(s), t3max=float(t3)))
json.dump(out, open('/home/user/MAJOR/lemma/ideaQ/k3_slices.json', 'w'), indent=1)
