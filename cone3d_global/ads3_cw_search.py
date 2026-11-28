"""2+1 vacuum test of the component-wise (CW) saturation question (CONE3D_GLOBAL.md, Sec. 5.3).

Arena: global AdS3 vacuum, boundary points (tau_k, theta_k) on a spacelike boundary slice tau(theta) with
|slope| <= s < 1.  Chord (geodesic) length, renormalised per endpoint:  l_pq = log(2(cos dtau - cos dtheta)).
Parties A..E,O are unions of consecutive arcs.  S(X) = min over non-crossing matchings (exact for vacuum AdS3).
For a balanced facet Q and a configuration with unique optimal matchings, write Q(S) = sum_C q_C l_C,
q_C = sum_X Q_X [C in M(X)].  CW saturation means q_C = 0 for all chords C.
Questions:
 (1) Hamilton-Jacobi / critical-point test: at every saturation the endpoint derivatives E_Q(k)=dQ/d theta_k
     (moving endpoint k along the slice) must vanish (the 2+1 theorem says the cone holds everywhere).
 (2) Do non-CW saturations exist on spacelike slices?  Hill-climb  min Q  over configurations, restricted to
     facets with D = sum_C |q_C| > 0, for slope bounds s = 0 (static), 0.5, 0.9, 0.99.
Run: python3 -I ads3_cw_search.py
"""
import json, math, os, random, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
F = json.load(open(os.path.join(HERE, '..', 'strips', 'data', 'facets_n5_all372.json')))
ORDER = F['subset_order']; FACETS = F['facets']
ORB = {i: o for o, idx in enumerate(F['facet_orbits']) for i in idx}
FIVE = [i for i in range(len(FACETS)) if ORB[i] >= 3]          # genuinely 5-party orbits
MMI = [i for i in range(len(FACETS)) if ORB[i] in (0, 1)]

def endpoints(labels, X):
    inX = [lab in X for lab in labels]
    return [k for k in range(len(labels)) if inX[k - 1] != inX[k]]

MC = {}
def matchings(pts):
    pts = tuple(pts)
    if pts in MC: return MC[pts]
    if not pts: return [[]]
    out = []; p = pts[0]
    for j in range(1, len(pts), 2):
        for a in matchings(pts[1:j]):
            for b in matchings(pts[j + 1:]):
                out.append([(p, pts[j])] + a + b)
    MC[pts] = out; return out

def lengths(th, ta):
    m = len(th); L = {}
    for i in range(m):
        for j in range(i + 1, m):
            c = math.cos(ta[i] - ta[j]) - math.cos(th[i] - th[j])
            L[(i, j)] = math.log(2 * c) if c > 0 else float('nan')
    return L

def evaluate(th, ta, labels, facets, tie_tol=0.0):
    """Returns (fi, Q, D, qC, Dmin): D = non-CW defect for the optimal matchings; Dmin = smallest defect over
    all choices of matchings within tie_tol of optimal (detects near-ties with a CW branch)."""
    L = lengths(th, ta)
    S, near = {}, {}
    for X in ORDER:
        Ms = matchings(endpoints(labels, X))
        vals = [sum(L[(min(a, b), max(a, b))] for a, b in mm) for mm in Ms]
        v = min(vals); S[X] = v
        order = sorted(range(len(Ms)), key=lambda q: vals[q])
        near[X] = [Ms[q] for q in order if vals[q] <= v + max(tie_tol, 1e-9)][:6]
    res = []
    for fi in facets:
        c = FACETS[fi]
        Q = sum(ci * S[X] for ci, X in zip(c, ORDER))
        sup = [(ci, X) for ci, X in zip(c, ORDER) if ci]
        if tie_tol == 0.0 and any(len(near[X]) > 1 for ci, X in sup): continue
        def defect(choice):
            qC = {}
            for (ci, X), mm in zip(sup, choice):
                for a, b in mm:
                    k = (min(a, b), max(a, b)); qC[k] = qC.get(k, 0) + ci
            return sum(abs(v) for v in qC.values()), qC
        D, qC = defect([near[X][0] for ci, X in sup])
        Dmin = D
        combos = 1
        for ci, X in sup: combos *= len(near[X])
        if combos > 1 and combos <= 4096:
            for ch in itertools.product(*[near[X] for ci, X in sup]):
                Dmin = min(Dmin, defect(ch)[0])
        res.append((fi, Q, D, qC, Dmin))
    return res, L

def slice_ok(th, ta, s):
    m = len(th); order = sorted(range(m), key=lambda k: th[k])
    for a in range(m):
        i, j = order[a], order[(a + 1) % m]
        dth = (th[j] - th[i]) % (2 * math.pi)
        if dth < 0.08 or abs(ta[j] - ta[i]) > s * dth: return False
    return True

def random_cfg(rng, m, s):
    while True:
        th = sorted(rng.uniform(0, 2 * math.pi) for _ in range(m))
        ta = [0.0] * m
        for k in range(1, m): ta[k] = ta[k - 1] + rng.uniform(-s, s) * (th[k] - th[k - 1])
        if slice_ok(th, ta, s): return th, ta

def search(s, rng, ncfg=25, iters=400):
    ratios = []; best_nonCW = float('inf'); best_genuine = float('inf'); best_rec = None; ncw_sat = 0; e_max = 0.0
    for c in range(ncfg):
        m = rng.choice([7, 8, 9])
        labels = [rng.choice('ABCDEO') for _ in range(m)]
        if len(set(labels) - {'O'}) < 4: continue
        th, ta = random_cfg(rng, m, s)
        def obj(th, ta):
            r, _ = evaluate(th, ta, labels, FIVE + MMI)
            vals = [Q / D for fi, Q, D, qC, Dm in r if D > 0]
            return min(vals) if vals else float('inf')
        cur = obj(th, ta)
        for it in range(iters):
            k = rng.randrange(m)
            th2, ta2 = th[:], ta[:]
            th2[k] += rng.gauss(0, 0.05)
            if s > 0: ta2[k] += rng.gauss(0, 0.05)
            th2 = [x % (2 * math.pi) for x in th2]
            # keep cyclic order of points
            if sorted(range(m), key=lambda q: th2[q]) != sorted(range(m), key=lambda q: th[q]): continue
            if not slice_ok(th2, ta2, s): continue
            v = obj(th2, ta2)
            if v <= cur: th, ta, cur = th2, ta2, v
        r, L = evaluate(th, ta, labels, FIVE + MMI)
        rt, _ = evaluate(th, ta, labels, FIVE + MMI, tie_tol=1e-3)
        genuine = [Q / D for fi, Q, D, qC, Dm in rt if D > 0 and Dm > 0]
        g = min(genuine) if genuine else float('inf')
        best_genuine = min(best_genuine, g)
        # (1) critical-point test at CW-saturated facets (D=0 and Q=0) and record
        for fi, Q, D, qC, Dm in r:
            if D == 0 and abs(Q) < 1e-9: ncw_sat += 1
        if cur < best_nonCW: best_nonCW, best_rec = cur, (labels, th, ta)
        cand = [(Q / D, fi, Q) for fi, Q, D, qC, Dm in r if D > 0]
        if cand:
            qd, fi, Q = min(cand)
            tstar = None
            for t in [10 ** (-k / 4) for k in range(40, -1, -1)]:
                rr, _ = evaluate(th, ta, labels, [fi], tie_tol=t)
                if rr and rr[0][4] == 0: tstar = t; break
            mm = len(th); od = sorted(range(mm), key=lambda q: th[q])
            slope = max(abs(ta[od[(a + 1) % mm]] - ta[od[a]]) / ((th[od[(a + 1) % mm]] - th[od[a]]) % (2 * math.pi)) for a in range(mm))
            ratios.append((Q, tstar, slope))
    return best_nonCW, best_genuine, ncw_sat, (best_rec, ratios)

def endpoint_derivative_check(rng, s, trials=200):
    """E_Q(k) = dQ/dtheta_k along the slice (tau follows the piecewise slice) at saturated facets."""
    worst = 0.0; n = 0
    for t in range(trials):
        m = rng.choice([7, 8, 9]); labels = [rng.choice('ABCDEO') for _ in range(m)]
        th, ta = random_cfg(rng, m, s)
        r, _ = evaluate(th, ta, labels, list(range(len(FACETS))))
        sat = [(fi, qC) for fi, Q, D, qC, Dm in r if abs(Q) < 1e-9 and ORB[fi] != 2]
        for fi, qC in sat:
            for k in range(m):
                h = 1e-6
                th2 = th[:]; th2[k] += h
                r2, _ = evaluate(th2, ta, labels, [fi])
                if r2:
                    worst = max(worst, abs(r2[0][1]) / h); n += 1
    return worst, n

rng = random.Random(3)
w, n = endpoint_derivative_check(rng, 0.7)
print(f'(1) slope bound 0.7: max |dQ/dtheta_k| / 1 over {n} (saturated facet, endpoint) pairs = {w:.2e}')
for s in (0.0, 0.5, 0.9, 0.99):
    b, bg, ncw, rec = search(s, rng)
    print(f'(2) slope bound s={s}: CW-saturated facet instances seen {ncw}; min over non-CW facets of Q/D '
          f'after hill-climb = {b:.2e}; same, excluding facets with a CW branch within 1e-3 (near-ties) = {bg:.2e}')
    rat = rec[1]
    small = [(Q, t, sl) for Q, t, sl in rat if Q < 1e-2]
    print(f'    tie-proximity: of {len(rat)} hill-climbed configs, {len(small)} reach a non-CW facet value Q<1e-2; '
          f'for these, (Q, smallest tie-tolerance t* exposing a CW-saturating branch, max slope):',
          [(f'{Q:.1e}', None if t is None else f'{t:.1e}', f'{sl:.3f}') for Q, t, sl in sorted(small)[:8]])
    withcw = [(Q, t) for Q, t, sl in small if t is not None]
    print(f'    summary: {len(withcw)}/{len(small)} have a CW-saturating branch within t*;'
          f' Q/t* range = {min([Q / t for Q, t in withcw], default=0):.2f}..{max([Q / t for Q, t in withcw], default=0):.2f};'
          f' without CW branch: {[(f"{Q:.1e}", f"{sl:.3f}") for Q, t, sl in small if t is None]}')
