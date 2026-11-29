# Random scan of t: compare min_C (rank-2) ratio with the witness value W(t) = min_i (1-2t_i) prod_{j!=i}(1-t_j).
# mode 'box': t in [0,1/2]^k (conjecture predicts min >= 0, and min == W);  mode 'all': t in [0,1]^k.
import sys, time, numpy as np
sys.path.insert(0, '/home/user/MAJOR/lemma/ideaQ')
from qlib import *
k, n, seed, mode, restarts = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5])
rng = np.random.default_rng(seed)
m = Model(3, k)
TOL = 1e-9
res = []
t0 = time.time()
for it in range(n):
    t = rng.uniform(0, 0.5, k) if mode == 'box' else rng.uniform(0, 1, k)
    v = min_ratio(m, t, r=2, restarts=restarts, rng=rng)
    res.append((t, v, witness_W(t)))
vals = np.array([v for _, v, _ in res]); W = np.array([w for _, _, w in res])
T = np.array([t for t, _, _ in res])
print(f"k={k} mode={mode} n={n} restarts={restarts} time={time.time()-t0:.0f}s")
print(f"  min over samples of min_C ratio: {vals.min():+.6e}")
print(f"  #samples with min_C < -1e-9 : {(vals < -TOL).sum()}   (box mode: conjecture says 0)")
print(f"  max |min - W|: {np.abs(vals-W).max():.3e};  #(min < W - 1e-7): {(vals < W - 1e-7).sum()}")
bad = np.argsort(vals)[:3]
for b in bad:
    print(f"    worst t={np.round(T[b],3)} min={vals[b]:+.6f} W={W[b]:+.6f}")
