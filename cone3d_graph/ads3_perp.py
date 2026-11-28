"""Canonical virtual crossings in AdS3: feet of the common (timelike) perpendicular of two linked HRT geodesics.

For linked (interleaving, causally shadowed) geodesics g,h, the critical point of F = -X(th_g).Y(th_h)
(embedding inner product; F = cos(proper time) on timelike pairs) inside the shadow is the common timelike
perpendicular.  Its feet are used as the virtual crossing points, and the label graph is checked exactly
(min-cut vs S for all 31 unions).  Also reports whether the feet coincide with the LP-feasible region.
Run: python3 -I ads3_perp.py seed ntrials
"""
import sys, math
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from mincut import mincut
from ads3_label_graph import random_config, EPS
from ads3_virtual import Config
from ads3_lp import LPArr, order_from, interleave


def emb(t, x, z):
    a = z * z + x * x - t * t
    return np.array([(a + 1) / (2 * z), t / z, x / z, (a - 1) / (2 * z)])


def dot(X, Y):
    return -X[0] * Y[0] - X[1] * Y[1] + X[2] * Y[2] + X[3] * Y[3]


def perp_feet(G, g, h, C):
    """return theta_g, theta_h of the common perpendicular (critical point of F in the timelike region)"""
    Gg, Gh = C.G[g], C.G[h]
    f = lambda v: -dot(emb(*Gg.pts(np.array(v[0]))), emb(*Gh.pts(np.array(v[1]))))
    # start at the most timelike sampled pair
    th = np.arccos(np.linspace(-0.99999, 0.99999, 1500))
    Pg = np.array([emb(*Gg.pts(np.array(a))) for a in th])
    Ph = np.array([emb(*Gh.pts(np.array(a))) for a in th])
    M = -(-Pg[:, None, 0] * Ph[None, :, 0] - Pg[:, None, 1] * Ph[None, :, 1] + Pg[:, None, 2] * Ph[None, :, 2] + Pg[:, None, 3] * Ph[None, :, 3])
    # timelike pairs: |F|<1. The perpendicular maximises proper time -> minimises F=cos(tau) over the timelike set
    Mt = np.where(np.abs(M) < 1, M, np.inf)
    k = np.unravel_index(np.argmin(Mt), M.shape)
    if not np.isfinite(Mt[k]):
        return None
    res = minimize(f, [th[k[0]], th[k[1]]], method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-14, 'maxiter': 4000})
    return res.x, res.fun


def arclen(Geo, th):
    th0 = math.asin(min(1.0, EPS / Geo.R))
    return math.log(math.tan(th / 2)) - math.log(math.tan(th0 / 2))


def score_positions(LA, pos):
    C = LA.C
    o = order_from(pos, LA)
    vid, edges, party, Ov = LA.structure(o)
    s = np.zeros(LA.nv)
    for k, v in LA.var.items():
        s[v] = pos[k]
    w = {e: f[0] + sum(c * s[v] for v, c in f[1].items()) for e, f in edges.items()}
    worst = math.inf
    for X in C.UN:
        val, _ = mincut(len(vid), {e: max(x, 0) for e, x in w.items()}, [party[i] for i in X],
                        [party[i] for i in range(C.n) if i not in X] + [Ov])
        worst = min(worst, val - C.S[X])
    return worst


if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    ntr = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    rng = np.random.default_rng(seed)
    res = []
    for tr in range(ntr):
        slope = [0.3, 0.6, 0.9, 0.97][tr % 4]
        P = random_config(rng, 5, slope)
        C = Config(P, 5)
        LA = LPArr(C)
        pos = {}
        inshadow = True
        nofeet = 0
        for (g, h) in LA.var:
            if (g, h) in pos:
                continue
            out = perp_feet(None, g, h, C)
            if out is None:
                print('  no sampled timelike pair for', g, h, '-> shadow midpoints'); nofeet += 1
                pos[g, h] = LA.initial()[g, h]; pos[h, g] = LA.initial()[h, g]; continue
            (tg, thh), F = out
            pos[g, h] = arclen(C.G[g], tg)
            pos[h, g] = arclen(C.G[h], thh)
            for key in [(g, h), (h, g)]:
                lo, hi = LA.shint[key]
                if not (lo - 1e-9 <= pos[key] <= hi + 1e-9):
                    inshadow = False
        w = score_positions(LA, pos)
        half = score_positions(LA, LA.initial())
        res.append(w)
        print(f'trial {tr} slope {slope}: perpendicular-feet graph worst = {w:+.6f}  (shadow-midpoint: {half:+.6f}); feet inside shadows: {inshadow}', flush=True)
    print('min over trials:', min(res))
