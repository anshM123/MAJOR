# Test: is min over rank-2 C of q/||C||^2 equal to the product-witness value W(t)=min_i (1-2t_i) prod_{j!=i}(1-t_j)?
import sys, time, numpy as np
sys.path.insert(0, '/home/user/MAJOR/lemma/ideaQ')
from qlib import *
k = int(sys.argv[1]); ntests = int(sys.argv[2]); restarts = int(sys.argv[3]); seed = int(sys.argv[4])
rng = np.random.default_rng(seed)
m = Model(3, k)
rows = []
t0 = time.time()
for it in range(ntests):
    t = rng.uniform(0, 1, k)
    if it < 3:  # include some boundary-ish cases
        t = np.array([0.5, *rng.uniform(0, 1, k - 1)]) if it == 0 else t
    val = min_ratio(m, t, r=2, restarts=restarts, rng=rng)
    W = witness_W(t)
    rows.append((t, val, W))
    print(f"t={np.round(t,3)} min={val:+.8f} W={W:+.8f} diff(min-W)={val-W:+.2e}", flush=True)
diffs = np.array([v - W for _, v, W in rows])
print(f"k={k}: max(min-W)={diffs.max():+.3e}  min(min-W)={diffs.min():+.3e}  (negative => true min below witness)  time {time.time()-t0:.0f}s")
