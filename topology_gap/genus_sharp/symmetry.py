"""Orientation-preserving combinatorial automorphisms of the triangulation that preserve
the arc lengths of a given surface (these are isometries of the surface)."""
import sys, json, numpy as np
from collections import deque
from hexsurf import *

def automorphisms(tri, a, tol=1e-9):
    nbr = tri['nbr']; nT = tri['nT']; te = tri['tri_edge']
    auts = []
    for t1 in range(nT):
        for r in range(3):
            # try map triangle 0 (side k) -> triangle t1 (side k+r)
            mp_ = {0: (t1, r)}; q = deque([0]); okk = True
            while q and okk:
                t = q.popleft(); (u, rr) = mp_[t]
                for k in range(3):
                    if abs(a[te[t][k]] - a[te[u][(k + rr) % 3]]) > tol: okk = False; break
                    t2, j2 = nbr[t][k]; u2, l2 = nbr[u][(k + rr) % 3]
                    r2 = (l2 - j2) % 3
                    if t2 in mp_:
                        if mp_[t2] != (u2, r2): okk = False; break
                    else:
                        mp_[t2] = (u2, r2); q.append(t2)
            if okk and len(mp_) == nT:
                # induced permutation of boundary components
                perm = {}
                for t in range(nT):
                    u, rr = mp_[t]
                    for k in range(3):
                        perm[tri['tri_vert'][t][k]] = tri['tri_vert'][u][(k + rr) % 3]
                auts.append(tuple(perm[v] for v in sorted(perm)))
    return auts

if __name__ == "__main__":
    N = int(sys.argv[1]); f = sys.argv[2]
    tri = tet_cover(N, find_cocycle(N))
    a = [float(v) for v in json.load(open(f))['arcs']]
    au = automorphisms(tri, a, tol=1e-7)
    print("arc-length-preserving automorphisms of this chart:", len(au), " boundary permutations:", sorted(set(au)))
    print("regular (all arcs equal) chart automorphisms:", len(automorphisms(tri, [1.0] * tri['nE'])))
