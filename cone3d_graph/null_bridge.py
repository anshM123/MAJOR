"""Null-bridged competitors in AdS3 (n=3: g=gamma_AB=g02, h=gamma_BC=g13).

The causal shadow of h on g is an arc [X1,X2] of g; each endpoint X is joined to a point Y(X) of h by a null
generator of h's null sheets (radial projection in h's rest frame).  Symmetrically for the shadow of g on h.
A null-bridged virtual crossing (X,Y) closes the four cut-and-paste competitors with a zero-area null segment:
   B  : |g[X->2]| + |h[1->Y]|  >= S(B)=L12 ?        ABC: |g[0->X]| + |h[Y->3]| >= L03 ?
   A  : |g[0->X]| + |h[1->Y]|  >= L01 ?             C  : |g[X->2]| + |h[Y->3]| >= L23 ?
Questions: (i) is every null-bridged competitor >= S ('bridge-maximin')?  (ii) does some bridge choice satisfy
all four (a null-bridged virtual arrangement)?  (iii) does the shadow box contain a feasible (X,Y)?
Run: python3 -I null_bridge.py seed ntrials
"""
import sys, math
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from ads3_label_graph import Geo, random_config

EPS = 1e-6


def arc(G, th1, th2):
    return abs(math.log(math.tan(th2 / 2)) - math.log(math.tan(th1 / 2)))


def anchors(G):
    th0 = math.asin(EPS / G.R)
    return th0, math.pi - th0   # theta=th0 is the RIGHT anchor


def shadow_ends(g, h, n=200001):
    th = np.linspace(*anchors(g), n)
    t, x, z = g.pts(th)
    sl = h.spacelike(t, x, z)
    idx = np.where(~sl)[0]
    if len(idx) == 0:
        return None
    ends = []
    for k in (idx[0], idx[-1]):
        # refine by bisection between neighbouring samples
        a, b = (th[k - 1], th[k]) if k == idx[0] else (th[k], th[k + 1])
        fa = h.spacelike(*[np.array([v]) for v in g.pts(np.array(a))])[0]
        for _ in range(60):
            m = 0.5 * (a + b)
            fm = h.spacelike(*[np.array([v]) for v in g.pts(np.array(m))])[0]
            if fm == fa:
                a = m
            else:
                b = m
        ends.append(0.5 * (a + b))
    return ends


def partner(g, h, thg):
    """theta on h of the point null-related to g(thg) (radial projection in h's rest frame)"""
    t, x, z = g.pts(np.array(thg))
    dt, dx = t - h.tc, x - h.xc
    xp = h.gam * (dx - h.beta * dt)
    return math.atan2(z, xp)   # rest-frame angle; theta=0 at x'=+R (right anchor)


def comps(g, h, X, Y, L):
    g0, g2 = anchors(g)   # g: theta small = right anchor (point 2), large = left anchor (point 0)
    h0, h3 = anchors(h)   # h: theta small = point 3, large = point 1
    gX2, g0X = arc(g, g0, X), arc(g, X, g2)
    h1Y, hY3 = arc(h, Y, h3), arc(h, h0, Y)
    return {'B': gX2 + h1Y - L['12'], 'ABC': g0X + hY3 - L['03'], 'A': g0X + h1Y - L['01'], 'C': gX2 + hY3 - L['23']}


if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    ntr = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    rng = np.random.default_rng(seed)
    stats = {'bridge_min': [], 'some_bridge_ok': 0, 'box_ok': 0, 'n': 0}
    for tr in range(ntr):
        P = random_config(rng, 3, [0.3, 0.6, 0.9, 0.97][tr % 4])
        g, h = Geo(P, 0, 2), Geo(P, 1, 3)
        L = {k: Geo(P, int(k[0]), int(k[1])).length(EPS) for k in ['12', '03', '01', '23']}
        eg, eh = shadow_ends(g, h), shadow_ends(h, g)
        if eg is None or eh is None:
            continue
        stats['n'] += 1
        cand = []
        for X in eg:
            cand.append(('N_h from X', X, partner(g, h, X)))
        for Y in eh:
            cand.append(('N_g from Y', partner(h, g, Y), Y))
        oks = []
        for name, X, Y in cand:
            c = comps(g, h, X, Y, L)
            stats['bridge_min'].append(min(c.values()))
            oks.append(min(c.values()) >= -1e-9)
        stats['some_bridge_ok'] += any(oks)
        # shadow box feasibility: grid over X in [eg], Y in [eh]
        Xs = np.linspace(min(eg), max(eg), 201); Ys = np.linspace(min(eh), max(eh), 201)
        best = -math.inf
        for X in Xs:
            for Y in Ys[::4]:
                c = comps(g, h, X, Y, L); best = max(best, min(c.values()))
        stats['box_ok'] += best >= -1e-6
        print(f'trial {tr}: bridged competitors min-slack per bridge choice:',
              [round(min(comps(g, h, X, Y, L).values()), 4) for _, X, Y in cand], ' shadow-box best', round(best, 5))
    bm = np.array(stats['bridge_min'])
    print(f"configs {stats['n']}; bridged competitors with slack<0: {np.mean(bm < -1e-9):.2f} (min {bm.min():.4f}); "
          f"configs where some single null bridge works: {stats['some_bridge_ok']}; shadow box feasible: {stats['box_ok']}")
