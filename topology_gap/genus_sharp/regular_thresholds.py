"""Regular right-angled-hexagon surfaces (all arcs equal a) for every 4-vertex
genus-1 triangulation with equal degrees: largest H = 6 beta(a) with E_H realised."""
import math, numpy as np
from hexsurf import *
from triangulations import *
tri0 = tet_cover(2, find_cocycle(2))
types = [nb for nb in all_types([list(r) for r in tri0['nbr']]) if degrees(nb) == [6, 6, 6, 6]]
for nb in types:
    tri = to_tri(nb)
    def m(a):
        S = Surface(tri, [a]*tri['nE']); return margin_fast(S, L=2*S.h.mean()+0.5)[0], S.h.mean()
    # scan a downward from large (small H, feasible) to small
    grid = np.linspace(4.0, 1.6, 121)
    last = None
    for a in grid:
        mm, H = m(a)
        if mm < 0: break
        last = (a, H)
    lo, hi = last[0], a
    for _ in range(50):
        mid = (lo+hi)/2
        if m(mid)[0] >= 0: lo = mid
        else: hi = mid
    mm, H = m(lo)
    print("type with edge multiset sizes", sorted(len(set(map(tuple, nb[t]))) for t in range(len(nb)))[:3], " threshold a=%.8f H=%.10f (H/2=%.6f per handle+1)" % (lo, H, H/2))
