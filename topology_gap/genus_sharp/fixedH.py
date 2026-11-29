"""At fixed boundary length H, maximise the cut margin t:
   internal singleton cuts >= H + t, internal pair cuts >= 2H + t.
Positive optimum => E_H realised at that genus.  Used to show the genus-1
realisable set contains [2H_c, H_1*] (numerically)."""
import sys, json, numpy as np
from scipy.optimize import minimize
from hexsurf import *
from opt_gen import build_constraints_k

def max_margin(tri, a0, H, kmax, outer=8, delta=1.0):
    nE = tri['nE']
    z = np.concatenate([np.log(a0), [0.0]])
    lo, hi = np.log(0.25), np.log(7.0)
    for it in range(outer):
        S = Surface(tri, np.exp(z[:-1]))
        geos = enumerate_fast(S, 2*max(S.h) + delta + 0.3, lenmax=2*max(S.h) + delta)
        curves = distinct_curves(S, geos)
        cons = build_constraints_k(S, curves, delta, kmax)
        used = sorted(set(i for (ix, r) in cons for i in ix)); remap = {i: k for k, i in enumerate(used)}
        wl = [curves[i]['states'] for i in used]; cons2 = [(tuple(remap[i] for i in ix), r) for (ix, r) in cons]
        cache = {}
        def get(zv):
            k = zv.tobytes()
            if k not in cache:
                cache.clear(); S2 = Surface(tri, np.exp(zv[:-1])); cache[k] = (S2, np.array([S2.word_length(w) for w in wl]))
            return cache[k]
        res = minimize(lambda zv: -zv[-1], z, method='SLSQP', bounds=[(lo, hi)]*nE + [(-5, 5)],
                       constraints=[{'type': 'eq', 'fun': lambda zv: get(zv)[0].h - H},
                                    {'type': 'ineq', 'fun': lambda zv: np.array([sum(get(zv)[1][i] for i in ix) - r*H - zv[-1] for (ix, r) in cons2])}],
                       options={'maxiter': 300, 'ftol': 1e-12})
        z = res.x
    S = Surface(tri, np.exp(z[:-1]))
    m, E = margin_fast(S, L=2*S.h.mean() + 0.5)
    return np.exp(z[:-1]), S.h, m

if __name__ == "__main__":
    tri = tet_cover(2, find_cocycle(2))
    d = json.load(open('g1_opt.json'))
    a = np.array([float(x) for x in d['arcs']])
    out = []
    for H in [5.03, 5.0, 4.95, 4.9, 4.8, 4.6, 4.3, 4.0, 3.5, 3.0, 2.5]:
        a, h, m = max_margin(tri, a, H, kmax=2)
        print("H=%.3f  boundary spread %.1e  max margin %.6f" % (H, np.ptp(h), m), flush=True)
        out.append(dict(H=H, margin=m, arcs=[float(v) for v in a]))
    json.dump(out, open('g1_fixedH.json', 'w'), indent=1)
