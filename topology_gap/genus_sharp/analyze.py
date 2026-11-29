import sys, json, numpy as np
from hexsurf import *
from opt_g1 import solve, build_constraints

def active_report(tri, a, tol=1e-6):
    S = Surface(tri, a); H = S.h.mean()
    geos = enumerate_fast(S, 2*H + 0.6, lenmax=2*H + 0.5)
    curves = distinct_curves(S, geos)
    cons = build_constraints(S, curves, 1e-5)
    b = S.bclass
    names = {b[0]:'1', b[1]:'2', b[2]:'3', b[3]:'4', b[0]^b[1]:'12|34', b[0]^b[2]:'13|24', b[0]^b[3]:'14|23'}
    print("H =", H, " boundary spread", np.ptp(S.h))
    rows = []
    for ix, r in cons:
        L = sum(curves[i]['len'] for i in ix)
        t = 0
        for i in ix: t ^= curves[i]['cls']
        rows.append((L - r*H, names.get(t, '?'), tuple(round(curves[i]['len'], 6) for i in ix), tuple(len(curves[i]['states']) for i in ix)))
    rows.sort()
    for row in rows: print("  slack %.2e  cut %-6s lengths %s  wordlen %s" % row)
    return S, curves, cons

if __name__ == "__main__":
    tri = tet_cover(2, find_cocycle(2))
    a = [1.781153,2.239160,2.281705,1.781153,1.781153,2.281705,2.239160,1.781153,2.342025,2.241913,1.781153,1.781153]
    a, h, m, E = solve(tri, np.array(a), delta=0.5, outer=6, verbose=True)
    print(repr(list(a)), h, m)
    S, curves, cons = active_report(tri, a)
    print("base edge / sheet per cover edge:", tri['base_of_edge'], tri['sheet_of_edge'])
