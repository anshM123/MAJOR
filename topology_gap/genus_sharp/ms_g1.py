import sys, numpy as np
from hexsurf import *
from opt_g1 import solve
c = find_cocycle(2); tri = tet_cover(2, c)
seeds = range(int(sys.argv[1]), int(sys.argv[2]))
scale = float(sys.argv[3])
for seed in seeds:
    rng = np.random.default_rng(seed)
    a0 = 2.0 * np.exp(scale * rng.standard_normal(12))
    try:
        a, h, m, E = solve(tri, a0, verbose=False, outer=10)
        print("RESULT", seed, scale, round(h.mean(), 10), "margin %.2e" % m, "a", " ".join("%.6f" % x for x in a), flush=True)
    except Exception as e:
        print("FAIL", seed, e, flush=True)
