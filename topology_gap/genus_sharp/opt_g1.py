"""Maximise H over genus-1 four-holed surfaces (12 arc lengths) with all boundaries = H
such that internal singleton cuts >= H and internal pair cuts >= 2H.
Active-set SLSQP with periodic complete re-enumeration."""
import math, time, random, sys, json
import numpy as np
from scipy.optimize import minimize
from hexsurf import *

def build_constraints(S, curves, delta, genus_k=2):
    H = S.h.mean()
    b = S.bclass
    targets = [(b[i], 1) for i in range(4)] + [(b[0]^b[1], 2), (b[0]^b[2], 2), (b[0]^b[3], 2)]
    bycls = {}
    for i, c in enumerate(curves):
        bycls.setdefault(c['cls'], []).append(i)
    cons = []  # list of (tuple of curve indices, req multiplier)
    for (t, r) in targets:
        req = r * H
        for i, c in enumerate(curves):
            if c['cls'] == t and c['len'] <= req + delta:
                cons.append(((i,), r))
        # pairs
        for i, c in enumerate(curves):
            if c['len'] > req + delta: continue
            for j in bycls.get(c['cls'] ^ t, []):
                if j <= i and curves[j]['cls'] != c['cls'] ^ t: continue
                if j < i: continue
                if c['len'] + curves[j]['len'] <= req + delta:
                    cons.append(((i, j), r))
    return cons

def solve(tri, a0, delta=1.0, outer=8, verbose=True, sym=None):
    """sym: optional matrix P (nE x k) so that a = exp(P @ y)."""
    nE = tri['nE']
    if sym is None:
        P = np.eye(nE)
    else:
        P = np.asarray(sym, float)
    y = np.linalg.lstsq(P, np.log(a0), rcond=None)[0]
    hist = []
    for it in range(outer):
        a = np.exp(P @ y)
        S = Surface(tri, a)
        H = S.h.mean()
        geos = enumerate_fast(S, 2 * H + delta + 0.3, lenmax=2 * H + delta)
        curves = distinct_curves(S, geos)
        cons = build_constraints(S, curves, delta)
        words = [c['states'] for c in curves]
        used = sorted(set(i for (ix, r) in cons for i in ix))
        remap = {i: k for k, i in enumerate(used)}
        wl = [words[i] for i in used]
        cons2 = [(tuple(remap[i] for i in ix), r) for (ix, r) in cons]
        m0, E0 = margin_fast(S, L=2 * H + 0.5)
        if verbose:
            print(f"  outer {it}: H={H:.10f} margin={m0:.3e} ncurves={len(curves)} active={len(used)} cons={len(cons2)}", flush=True)
        hist.append((H, m0))
        # objective/constraints in y
        def geom(yv):
            S2 = Surface(tri, np.exp(P @ yv))
            L = np.array([S2.word_length(w) for w in wl])
            return S2, L
        cache = {}
        def get(yv):
            k = yv.tobytes()
            if k not in cache:
                cache.clear(); cache[k] = geom(yv)
            return cache[k]
        def fobj(yv):
            S2, L = get(yv); return -S2.h.mean()
        def ceq(yv):
            S2, L = get(yv); return S2.h[1:] - S2.h[0]
        def cineq(yv):
            S2, L = get(yv); Hm = S2.h.mean()
            return np.array([sum(L[i] for i in ix) - r * Hm for (ix, r) in cons2])
        lo, hi = np.log(0.25), np.log(7.0)
        res = minimize(fobj, np.clip(y, lo, hi), method='SLSQP', bounds=[(lo, hi)] * len(y),
                       constraints=[{'type': 'eq', 'fun': ceq}, {'type': 'ineq', 'fun': cineq}],
                       options={'maxiter': 200, 'ftol': 1e-12})
        ynew = res.x
        # verify completely
        S2 = Surface(tri, np.exp(P @ ynew))
        m1, E1 = margin_fast(S2, L=2 * S2.h.mean() + 0.5)
        if verbose:
            print(f"     slsqp: H={S2.h.mean():.10f} hspread={np.ptp(S2.h):.2e} true margin={m1:.3e} ({res.message})", flush=True)
        y = ynew
        if it > 0 and abs(hist[-1][0] - S2.h.mean()) < 1e-10 and m1 > -1e-9:
            break
    a = np.exp(P @ y)
    S = Surface(tri, a)
    m, E = margin_fast(S, L=2 * S.h.mean() + 0.5)
    return a, S.h, m, E

if __name__ == "__main__":
    c = find_cocycle(2); tri = tet_cover(2, c)
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    rng = np.random.default_rng(seed)
    a0 = 2.0157 * np.exp(0.15 * rng.standard_normal(12))
    a, h, m, E = solve(tri, a0)
    print("RESULT seed", seed, "H", h.mean(), "margin", m, "a", list(a))
