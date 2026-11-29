"""Basin hopping (iterated local search) on the cut-constrained maximisation of H."""
import sys, json, time, numpy as np
from hexsurf import *
from opt_gen import solve_gen
N = int(sys.argv[1]); seed = int(sys.argv[2]); iters = int(sys.argv[3]); scale = float(sys.argv[4])
src = sys.argv[5]; out = sys.argv[6]
tri = tet_cover(N, find_cocycle(N))
rng = np.random.default_rng(seed)
if src.endswith('.json'):
    best_a = np.array([float(v) for v in json.load(open(src))['arcs']])
else:
    # pick best RESULT line from log files
    import glob
    bestH, best_a = 0, None
    for f in glob.glob(src):
        for line in open(f):
            if line.startswith('RESULT'):
                p = line.split(); H = float(p[3]); m = float(p[5])
                if m > -1e-9 and H > bestH:
                    bestH, best_a = H, np.array([float(v) for v in p[p.index('a')+1:]])
S = Surface(tri, best_a); bestH = S.h.mean()
print("start H", bestH, flush=True)
for it in range(iters):
    a0 = best_a * np.exp(scale * rng.standard_normal(len(best_a)))
    try:
        a, h, m, E = solve_gen(tri, a0, kmax=N, delta=0.6)
    except Exception as e:
        print("iter", it, "FAIL", repr(e)[:60], flush=True); continue
    tag = ""
    if m > -1e-9 and np.ptp(h) < 1e-8 and h.mean() > bestH + 1e-9:
        bestH, best_a = h.mean(), a; tag = "  *** new best"
        json.dump(dict(H=float(bestH), arcs=[float(v) for v in best_a]), open(out, 'w'), indent=1)
    print("iter %d H %.10f margin %.1e best %.10f%s" % (it, h.mean(), m, bestH, tag), flush=True)
