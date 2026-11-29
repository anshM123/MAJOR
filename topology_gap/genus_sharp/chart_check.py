"""Independent global check of H_1*: multistart in other triangulation charts."""
import sys, time, pickle, numpy as np
from hexsurf import *
from triangulations import *
from opt_gen import solve_gen
tri0 = tet_cover(2, find_cocycle(2))
types = all_types([list(r) for r in tri0['nbr']])
want = [tuple(int(x) for x in s.split(',')) for s in sys.argv[1].split(';')]
nseed = int(sys.argv[2])
for dg in want:
    cands = [nb for nb in types if tuple(degrees(nb)) == dg]
    nb = cands[0]
    tri = to_tri(nb)
    best = 0
    for seed in range(nseed):
        rng = np.random.default_rng(seed)
        a0 = np.exp(rng.uniform(np.log(1.6), np.log(4.5), tri['nE']))
        try:
            a, h, m, E = solve_gen(tri, a0, kmax=2)
            if m > -1e-8: best = max(best, h.mean())
            print("chart", dg, "seed", seed, "H %.10f margin %.1e" % (h.mean(), m), flush=True)
        except Exception as e:
            print("chart", dg, "seed", seed, "FAIL", repr(e)[:60], flush=True)
    print("BEST in chart", dg, "%.10f" % best, flush=True)
