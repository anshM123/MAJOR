import sys, time, numpy as np
from hexsurf import *
from opt_gen import solve_gen
tri = tet_cover(3, find_cocycle(3))
s0, s1, sc = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
for seed in range(s0, s1):
    rng = np.random.default_rng(seed)
    a0 = 2.0157 * np.exp(sc * rng.standard_normal(18))
    t = time.time()
    try:
        a, h, m, E = solve_gen(tri, a0, kmax=3, verbose=False, delta=0.6)
    except Exception as e:
        print("FAIL", seed, repr(e)[:80], flush=True); continue
    print("RESULT", seed, sc, "%.10f" % h.mean(), "margin %.2e" % m, "t %.0f" % (time.time()-t), "a", " ".join("%.6f" % x for x in a), flush=True)
