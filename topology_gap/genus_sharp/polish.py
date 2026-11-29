"""Polish a numerical optimum: solve (boundary equalities + active cut equalities) = 0
to high precision with Newton, then re-verify the complete cut condition."""
import sys, json, numpy as np, mpmath as mp
from hexsurf import *
from mpsurf import MPSurface
from opt_g1 import build_constraints

def polish(tri, a, delta=1e-6, dps=40, ncomp=2):
    S = Surface(tri, a); H = S.h.mean()
    geos = enumerate_fast(S, 2*H + 0.6, lenmax=2*H + 0.5)
    curves = distinct_curves(S, geos)
    cons = build_constraints(S, curves, delta)
    nfree = tri['nE'] - (S.nV - 1)
    print("active constraints:", len(cons), " free dims:", nfree)
    mp.mp.dps = dps
    words = [curves[i]['states'] for i in range(len(curves))]
    def F(*x):
        M = MPSurface(tri, x)
        out = [M.h[v] - M.h[0] for v in range(1, M.nV if hasattr(M,'nV') else len(M.h))]
        Hm = sum(M.h) / len(M.h)
        for ix, r in cons:
            out.append(sum(M.word_length(words[i]) for i in ix) - r * Hm)
        return out
    x0 = [mp.mpf(v) for v in a]
    if len(cons) + S.nV - 1 != tri['nE']:
        print("WARNING: system not square", len(cons) + S.nV - 1, tri['nE'])
        return None
    x = mp.findroot(F, x0, tol=mp.mpf(10)**(-dps+5), maxsteps=50)
    xs = [x[i] for i in range(tri['nE'])]
    M = MPSurface(tri, xs)
    Hm = sum(M.h) / len(M.h)
    res = max(abs(v) for v in F(*xs))
    return xs, Hm, res

if __name__ == "__main__":
    tri = tet_cover(2, find_cocycle(2))
    a = [1.781152730982929, 2.239160185422091, 2.2817049183169438, 1.7811527309829263, 1.781152730982911, 2.281704918316921, 2.2391601854220395, 1.7811527309829627, 2.3420248749600057, 2.2419132567587763, 1.7811527309829682, 1.7811527309829605]
    xs, Hm, res = polish(tri, a)
    print("H_1* =", mp.nstr(Hm, 30), " residual", mp.nstr(res, 3))
    print("arcs:", [mp.nstr(v, 20) for v in xs])
    # re-verify in double precision: all cuts
    S = Surface(tri, [float(v) for v in xs])
    m, E = margin_fast(S, L=2*S.h.mean()+0.5)
    print("double-precision complete margin:", m, E)
    json.dump(dict(H=str(Hm), arcs=[str(v) for v in xs]), open('g1_opt.json', 'w'), indent=1)
