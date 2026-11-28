"""Covariant 'label graph' test in Poincare AdS3 with a zigzag boundary Cauchy slice.

Construction tested (CONE3D_GRAPH.md, Sec. 2):
  * HRT surface of every union U of the 5 boundary arcs = minimal non-crossing matching of its endpoints
    (pure AdS3; geodesic lengths log((dx^2-dt^2)/eps^2)).
  * Every point p of every HRT geodesic g gets, for each union W with g not in gamma_W, the label
        1  if p in int D(H_W)   (entanglement wedge of W)
        0  if p in int D(H_W^c) (entanglement wedge of the complement)
        *  otherwise (p timelike to gamma_W: causal shadow)
  * '*' is resolved by a convention (C0: *->0, C1: *->1, or per-W choices).
  * Vertices = realised label vectors; each geodesic bin is an edge between its two side labels,
    weight = regulated length of the bin.
  * Compare min-cut(U) with S_HRT(U) for all 31 unions.  min-cut <= S always holds by construction.
Run:  python3 -I ads3_label_graph.py [seed] [ntrials]
"""
import sys, itertools, math
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from mincut import mincut

EPS = 1e-3          # z cutoff
NB = 600            # bins per geodesic
NH = 3000           # samples of the other geodesic for causal tests


def unions(n):
    return [frozenset(c) for r in range(1, n + 1) for c in itertools.combinations(range(n), r)]


def endpoints(U, n):
    """arc k lies between points k and k+1 (k=0..n-1); outside is O"""
    inU = lambda k: (0 <= k < n) and (k in U)
    return [k for k in range(n + 1) if inU(k - 1) != inU(k)]


def best_matching(pts, L):
    """min-weight non-crossing perfect matching of sorted point list (interval DP)"""
    from functools import lru_cache
    pts = tuple(pts)

    @lru_cache(None)
    def f(i, j):  # match pts[i..j] (inclusive), length even
        if i > j:
            return 0.0, ()
        best = (math.inf, ())
        for k in range(i + 1, j + 1, 2):
            a, ma = f(i + 1, k - 1)
            b, mb = f(k + 1, j)
            v = L[pts[i], pts[k]] + a + b
            if v < best[0]:
                best = (v, ((pts[i], pts[k]),) + ma + mb)
        return best
    return f(0, len(pts) - 1)


class Geo:
    def __init__(self, P, i, j):
        (ta, xa), (tb, xb) = P[i], P[j]
        self.ij = (i, j)
        dx, dt = xb - xa, tb - ta
        assert abs(dt) < dx
        self.tc, self.xc = (ta + tb) / 2, (xa + xb) / 2
        self.beta = dt / dx
        self.gam = 1 / math.sqrt(1 - self.beta ** 2)
        self.R = math.sqrt(dx * dx - dt * dt) / 2
        u = lambda t, x: x - t
        v = lambda t, x: x + t
        ua, va, ub, vb = u(ta, xa), v(ta, xa), u(tb, xb), v(tb, xb)
        # future tip (u=ua, v=vb), past tip (u=ub, v=va)
        self.Tp, self.Xp = (vb - ua) / 2, (ua + vb) / 2
        self.Tm, self.Xm = (va - ub) / 2, (ub + va) / 2

    def pts(self, th):
        c, s = np.cos(th), np.sin(th)
        t = self.tc + self.gam * self.beta * self.R * c
        x = self.xc + self.gam * self.R * c
        z = self.R * s
        return t, x, z

    def bins(self, nb, eps):
        th0 = math.asin(min(1.0, eps / self.R))
        edges = np.linspace(th0, math.pi - th0, nb + 1)
        F = lambda th: np.log(np.tan(th / 2))
        w = F(edges[1:]) - F(edges[:-1])
        mid = 0.5 * (edges[1:] + edges[:-1])
        return mid, w

    def length(self, eps):
        th0 = math.asin(min(1.0, eps / self.R))
        return 2 * math.log(1 / math.tan(th0 / 2))

    def rest(self, t, x, z):
        dt, dx = t - self.tc, x - self.xc
        tp = self.gam * (dt - self.beta * dx)
        xp = self.gam * (dx - self.beta * dt)
        return tp, np.sqrt(xp ** 2 + z ** 2)

    def inner(self, t, x, z):
        tp, r = self.rest(t, x, z)
        return r < self.R - np.abs(tp)

    def spacelike(self, t, x, z):
        """p spacelike to every point of this geodesic: |r-R| > |t'| in its rest frame
        (conformally flat; nearest point of the semicircle to (x',z) is radial)"""
        tp, r = self.rest(t, x, z)
        return np.abs(r - self.R) > np.abs(tp)


def run(P, n, conv='C0', verbose=False, report_shadow=False):
    m = n + 1
    UN = unions(n)
    L = {}
    G = {}
    for i in range(m):
        for j in range(i + 1, m):
            G[i, j] = Geo(P, i, j)
            L[i, j] = G[i, j].length(EPS)
    gam = {}
    S = {}
    for U in UN:
        val, mt = best_matching(endpoints(U, n), L)
        gam[U] = set(mt)
        S[U] = val
    used = sorted(set().union(*gam.values()))
    # per geodesic sample labels
    edges = {}
    ebyg = {}
    vid = {}

    def V(lab):
        if lab not in vid:
            vid[lab] = len(vid)
        return vid[lab]

    shadow_len = 0.0
    shadow_info = {}
    for gij in used:
        g = G[gij]
        mid, w = g.bins(NB, EPS)
        t, x, z = g.pts(mid)
        nb = len(mid)
        labs = np.zeros((nb, len(UN)), dtype=np.int8)  # 0,1, 2 = shadow ; for surfaces: -1 placeholder
        inner_side = np.zeros((nb, len(UN)), dtype=np.int8)
        outer_side = np.zeros((nb, len(UN)), dtype=np.int8)
        for a, U in enumerate(UN):
            others = [h for h in gam[U] if h != gij]
            par = np.zeros(nb, dtype=np.int64)
            sl = np.ones(nb, dtype=bool)
            for h in others:
                H = G[h]
                sl &= H.spacelike(t, x, z)
                par += H.inner(t, x, z)
            if gij in gam[U]:
                if not sl.all():
                    print('WARNING: surface pieces of one HRT surface not mutually spacelike', U, gij)
                labs[:, a] = -1
                inner_side[:, a] = (par + 1) % 2
                outer_side[:, a] = par % 2
            else:
                lab = (par % 2).astype(np.int8)
                lab[~sl] = 2
                labs[:, a] = lab
                inner_side[:, a] = lab
                outer_side[:, a] = lab
                if (~sl).any():
                    shadow_info.setdefault(gij, []).append((tuple(sorted(U)), float(w[~sl].sum())))
        # resolve shadows
        for k in range(nb):
            li = []
            lo = []
            for a, U in enumerate(UN):
                if labs[k, a] == 2:
                    if conv == 'C0':
                        b = 0
                    elif conv == 'C1':
                        b = 1
                    else:
                        b = conv[(U, gij)]
                    li.append(b); lo.append(b)
                else:
                    li.append(int(inner_side[k, a])); lo.append(int(outer_side[k, a]))
            e = (V(tuple(li)), V(tuple(lo)))
            e = tuple(sorted(e))
            edges[e] = edges.get(e, 0.0) + w[k]
            comp = ebyg.setdefault(e, {})
            comp[gij] = comp.get(gij, 0.0) + w[k]
        shadow_len += 0.0
    party = [V(tuple(int(i in U) for U in UN)) for i in range(n)]
    Ov = V(tuple(0 for U in UN))
    res = {}
    worst = 0.0
    for U in UN:
        Sset = [party[i] for i in U]
        Tset = [party[i] for i in range(n) if i not in U] + [Ov]
        val, side = mincut(len(vid), edges, Sset, Tset)
        res[U] = (S[U], val)
        if verbose and val < S[U] - 1e-6:
            used_g = {}
            for e, c in edges.items():
                if (e[0] in side) != (e[1] in side):
                    for gg, ww in ebyg[e].items():
                        used_g[gg] = used_g.get(gg, 0.0) + ww
            print('  U =', ''.join('ABCDE'[i] for i in sorted(U)), 'S =', round(S[U], 4), 'mincut =', round(val, 4),
                  'gamma_U =', sorted(gam[U]), ' cut uses', {g: round(v, 3) for g, v in sorted(used_g.items())},
                  ' full lengths', {g: round(L[g], 3) for g in used_g})
        worst = min(worst, val - S[U])
    return S, res, worst, shadow_info, gam


def random_config(rng, n, slope):
    m = n + 1
    dx = rng.uniform(0.3, 1.5, size=m - 1)
    s = rng.uniform(-slope, slope, size=m - 1)
    x = np.concatenate([[0], np.cumsum(dx)])
    t = np.concatenate([[0], np.cumsum(s * dx)])
    return list(zip(t, x))


if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    ntr = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    n = 5
    rng = np.random.default_rng(seed)
    # static control
    P = random_config(rng, n, 0.0)
    S, res, worst, sh, gam = run(P, n, 'C0')
    print('static control: worst (mincut - S) =', worst, ' shadows:', len(sh))
    for tr in range(ntr):
        slope = [0.3, 0.6, 0.9][tr % 3]
        P = random_config(rng, n, slope)
        out = {}
        for conv in ['C0', 'C1']:
            S, res, worst, sh, gam = run(P, n, conv)
            bad = [(''.join('ABCDE'[i] for i in sorted(U)), round(a, 4), round(b, 4)) for U, (a, b) in res.items() if b < a - 1e-6]
            out[conv] = (worst, bad)
        nsh = sum(len(v) for v in sh.values())
        print(f'trial {tr} slope {slope}: shadow (geodesic,W) pairs = {nsh}')
        for conv in out:
            print(f'   {conv}: worst mincut-S = {out[conv][0]:.5f}; violated unions: {out[conv][1][:6]}')
