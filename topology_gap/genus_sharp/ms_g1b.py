import sys, numpy as np, time
from hexsurf import *
from opt_g1 import solve
c = find_cocycle(2); tri = tet_cover(2, c)
s0, s1, mode = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
for seed in range(s0, s1):
    rng = np.random.default_rng(seed)
    if mode == 'wide':
        a0 = np.exp(rng.uniform(np.log(1.6), np.log(4.5), 12))
    else:
        a0 = 2.0 * np.exp(float(mode) * rng.standard_normal(12))
    t = time.time()
    try:
        a, h, m, E = solve(tri, a0, verbose=False, outer=10, delta=0.8)
        print("RESULT", seed, mode, "%.10f" % h.mean(), "margin %.2e" % m, "t %.0f" % (time.time()-t), "a", " ".join("%.6f" % x for x in a), flush=True)
    except Exception as e:
        print("FAIL", seed, repr(e)[:80], flush=True)
