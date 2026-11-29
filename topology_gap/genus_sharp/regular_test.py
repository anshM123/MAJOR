"""Regular right-angled-hexagon surfaces (all arcs equal) attain the new capacity bound.
Test every 4-vertex genus-1 (and genus-0) triangulation with equal degrees."""
import math, numpy as np
from scipy.optimize import brentq
from hexsurf import *
from triangulations import *

def d0(H): return 2*math.asinh(1/math.tanh(H/2))
for N in (1, 2):
    tri0 = tet_cover(N, find_cocycle(N) if N > 1 else (0,)*6)
    types = all_types([list(r) for r in tri0['nbr']])
    print("N=%d: %d combinatorial types; degree sequences:" % (N, len(types)), sorted(set(tuple(degrees(t)) for t in types)))
    for nb in types:
        if len(set(degrees(nb))) != 1: continue
        tri = to_tri(nb)
        dg = degrees(nb)[0]
        # H(a) = dg * beta(a,a,a); solve a = d0(H(a))
        beta = lambda a: math.acosh((math.cosh(a)+math.cosh(a)**2)/math.sinh(a)**2)
        a = brentq(lambda a: a - d0(dg*beta(a)), 0.5, 5)
        S = Surface(tri, [a]*tri['nE'])
        m, E = margin_fast(S, L=2*S.h.mean()+0.5)
        print("  regular type: a=%.6f H=%.10f margin=%.6f  E=%s" % (a, S.h.mean(), m, np.round(E, 5)))
