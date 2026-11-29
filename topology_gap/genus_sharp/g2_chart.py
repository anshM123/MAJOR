"""Genus-2 multistart in a different triangulation chart (random flips of the cover chart)."""
import sys, time, random, numpy as np
from hexsurf import *
from triangulations import flip, degrees, to_tri
from opt_gen import solve_gen
random.seed(int(sys.argv[1]))
tri0 = tet_cover(3, find_cocycle(3))
nb = [list(r) for r in tri0['nbr']]
for _ in range(400):
    t, j = random.randrange(len(nb)), random.randrange(3)
    nn = flip(nb, t, j)
    if nn is not None and min(degrees(nn)) >= 6:
        nb = nn
print("chart degrees", degrees(nb), flush=True)
tri = to_tri(nb)
for seed in range(int(sys.argv[2]), int(sys.argv[3])):
    rng = np.random.default_rng(seed)
    a0 = np.exp(rng.uniform(np.log(1.7), np.log(3.5), tri['nE']))
    try:
        a, h, m, E = solve_gen(tri, a0, kmax=3, delta=0.6)
        print("RESULT", seed, "%.10f" % h.mean(), "margin %.2e" % m, flush=True)
    except Exception as e:
        print("FAIL", seed, repr(e)[:60], flush=True)
