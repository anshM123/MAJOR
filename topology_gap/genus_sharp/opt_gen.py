"""Generic optimiser: genus g = N-1 four-holed surfaces in the N-fold tetrahedral-cover
chart (6N arcs).  Maximise H with all boundaries = H, internal singleton cuts >= H,
internal pair cuts >= 2H; cuts = unions of <= kmax closed geodesics with the right Z/2 class
(kmax = g+1 suffices for minimal cuts: g = g_W + g_W' + k - 1)."""
import math, time, sys
import numpy as np
from scipy.optimize import minimize
from hexsurf import *

def build_constraints_k(S, curves, delta, kmax):
    H = S.h.mean()
    b = S.bclass
    targets = [(b[i], 1) for i in range(4)] + [(b[0]^b[1], 2), (b[0]^b[2], 2), (b[0]^b[3], 2)]
    order = sorted(range(len(curves)), key=lambda i: curves[i]['len'])
    bycls = {}
    for i in order:
        bycls.setdefault(curves[i]['cls'], []).append(i)
    lmin = curves[order[0]]['len'] if curves else 0
    cons = set()
    for (t, r) in targets:
        req = r * H
        lim = req + delta
        def rec(start_pos, chosen, cls, tot):
            # try to close with one more curve of class cls^t
            need = cls ^ t
            for j in bycls.get(need, []):
                if tot + curves[j]['len'] > lim: break
                if chosen and j < chosen[-1]: continue
                cons.add((tuple(sorted(chosen + [j])), r))
            if len(chosen) + 1 >= kmax: return
            for p in range(start_pos, len(order)):
                i = order[p]
                if tot + curves[i]['len'] + lmin > lim: break
                rec(p + 1, chosen + [i], cls ^ curves[i]['cls'], tot + curves[i]['len'])
        rec(0, [], 0, 0.0)
    return sorted(cons)

def solve_gen(tri, a0, kmax, delta=0.8, outer=40, verbose=False, maxiter=300, tr=0.25, maxnodes=400_000_000):
    nE = tri['nE']
    y = np.log(np.asarray(a0, float))
    lo, hi = np.log(0.6), np.log(6.0)
    hist = []
    for it in range(outer):
        S = Surface(tri, np.exp(y)); H = S.h.mean()
        geos = enumerate_fast(S, 2 * H + delta + 0.3, lenmax=2 * H + delta, maxnodes=maxnodes)
        curves = distinct_curves(S, geos)
        cons = build_constraints_k(S, curves, delta, kmax)
        used = sorted(set(i for (ix, r) in cons for i in ix))
        remap = {i: k for k, i in enumerate(used)}
        wl = [curves[i]['states'] for i in used]
        cons2 = [(tuple(remap[i] for i in ix), r) for (ix, r) in cons]
        if verbose:
            m0, E0 = margin_fast(S, L=2*H+0.5)
            print(f"  outer {it}: H={H:.10f} margin={m0:.3e} ncurves={len(curves)} active={len(used)} cons={len(cons2)}", flush=True)
        cache = {}
        WB = WordBatch(S, wl)
        def get(yv):
            k = yv.tobytes()
            if k not in cache:
                cache.clear()
                S2 = Surface(tri, np.exp(yv))
                cache[k] = (S2, WB.lengths(S2))
            return cache[k]
        fobj = lambda yv: -get(yv)[0].h.mean()
        ceq = lambda yv: get(yv)[0].h[1:] - get(yv)[0].h[0]
        def cin(yv):
            S2, L = get(yv); Hm = S2.h.mean()
            return np.array([sum(L[i] for i in ix) - r * Hm for (ix, r) in cons2])
        bnds = [(max(lo, v - tr), min(hi, v + tr)) for v in np.clip(y, lo, hi)]
        res = minimize(fobj, np.clip(y, lo, hi), method='SLSQP', bounds=bnds,
                       constraints=[{'type': 'eq', 'fun': ceq}, {'type': 'ineq', 'fun': cin}],
                       options={'maxiter': maxiter, 'ftol': 1e-12})
        y = res.x
        S2 = Surface(tri, np.exp(y))
        m1, E1 = margin_fast_nb(S2, 2 * S2.h.mean() + 0.5, maxnodes)
        if verbose:
            print(f"     slsqp: H={S2.h.mean():.10f} spread={np.ptp(S2.h):.1e} true margin={m1:.3e} ({res.message})", flush=True)
        hist.append(S2.h.mean())
        if it > 0 and abs(hist[-1] - hist[-2]) < 1e-10 and m1 > -1e-9:
            break
    S = Surface(tri, np.exp(y))
    m, E = margin_fast(S, L=2 * S.h.mean() + 0.5)
    return np.exp(y), S.h, m, E

def margin_fast_nb(S, L, maxnodes):
    H = S.h.mean(); b = S.bclass
    targets = [b[0], b[1], b[2], b[3], b[0] ^ b[1], b[0] ^ b[2], b[0] ^ b[3]]
    olen, ocls, ost, onl, otb = enumerate_fast(S, L, raw=True, maxnodes=maxnodes)
    import heapq
    m = {}
    for l, c in zip(olen, ocls):
        c = int(c)
        if l < m.get(c, math.inf): m[c] = float(l)
    dist = {0: 0.0}; pq = [(0.0, 0)]; items = list(m.items())
    while pq:
        d, c = heapq.heappop(pq)
        if d > dist.get(c, math.inf): continue
        for (cc, w) in items:
            n2 = c ^ cc; nd = d + w
            if nd < dist.get(n2, math.inf) - 1e-15:
                dist[n2] = nd; heapq.heappush(pq, (nd, n2))
    E = [dist.get(t, math.inf) for t in targets]
    return min(min(E[:4]) - H, min(E[4:]) - 2 * H), E

if __name__ == "__main__":
    N = int(sys.argv[1]); s0, s1 = int(sys.argv[2]), int(sys.argv[3]); mode = sys.argv[4]
    tri = tet_cover(N, find_cocycle(N))
    print("cocycle", find_cocycle(N), "nE", tri['nE'], flush=True)
    for seed in range(s0, s1):
        rng = np.random.default_rng(seed)
        nE = tri['nE']
        if mode == 'wide':
            a0 = np.exp(rng.uniform(np.log(1.6), np.log(4.5), nE))
        else:
            a0 = 2.0 * np.exp(float(mode) * rng.standard_normal(nE))
        t = time.time()
        try:
            a, h, m, E = solve_gen(tri, a0, kmax=N, verbose=(seed == s0))
            print("RESULT", seed, mode, "%.10f" % h.mean(), "margin %.2e" % m, "t %.0f" % (time.time()-t),
                  "a", " ".join("%.6f" % x for x in a), flush=True)
        except Exception as e:
            print("FAIL", seed, repr(e)[:100], flush=True)
