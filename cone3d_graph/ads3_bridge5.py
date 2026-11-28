"""(1) Verify the chiral identity for null-bridged competitors on many random 4-point configurations.
(2) Use null-bridged virtual crossings, chosen by a uniform chirality rule, for 5 parties and test the cell graph.

Identity (numerical): for linked g=(i,k), h=(j,l), i<j<k<l, each of the 4 null bridges (X,Y) gives
   B-competitor slack   in {SSA_u, SSA_v},   A-competitor slack in {WM_u, WM_v}   (and complements),
where SSA_w = lw(i,k)+lw(j,l)-lw(j,k)-lw(i,l), WM_w = lw(i,k)+lw(j,l)-lw(i,j)-lw(k,l), lw(a,b)=log|w_b-w_a|,
u=x-t, v=x+t.  The 4 bridges realise the 4 assignments (B,A) in {u,v}^2.
Run: python3 -I ads3_bridge5.py seed ntrials
"""
import sys, math, itertools
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from ads3_label_graph import Geo, random_config
import ads3_label_graph as ALG
from null_bridge import shadow_ends, partner, anchors, arc
from ads3_virtual import Config
from ads3_lp import LPArr, order_from
from ads3_perp import score_positions

EPSB = 1e-6


def chiral(P, i, j, k, l):
    out = {}
    for name, w in (('u', [x - t for t, x in P]), ('v', [x + t for t, x in P])):
        f = lambda a, b: math.log(abs(w[b] - w[a]))
        out['SSA' + name] = f(i, k) + f(j, l) - f(j, k) - f(i, l)
        out['WM' + name] = f(i, k) + f(j, l) - f(i, j) - f(k, l)
    return out


def bridges(P, g, h):
    """g=(i,k), h=(j,l) with i<j<k<l. returns list of (thg, thh, Bslack, Aslack)"""
    G, H = Geo(P, *g), Geo(P, *h)
    (i, k), (j, l) = g, h
    L = lambda a, b: Geo(P, a, b).length(EPSB)
    g0, g2 = math.asin(EPSB / G.R), math.pi - math.asin(EPSB / G.R)
    h0, h3 = math.asin(EPSB / H.R), math.pi - math.asin(EPSB / H.R)
    out = []
    eg, eh = shadow_ends(G, H), shadow_ends(H, G)
    if eg is None or eh is None:
        return None
    pairs = [(X, partner(G, H, X)) for X in eg] + [(partner(H, G, Y), Y) for Y in eh]
    for X, Y in pairs:
        gXk = abs(math.log(math.tan(X / 2)) - math.log(math.tan(g0 / 2)))     # X -> right anchor k
        giX = abs(math.log(math.tan(g2 / 2)) - math.log(math.tan(X / 2)))     # left anchor i -> X
        hjY = abs(math.log(math.tan(h3 / 2)) - math.log(math.tan(Y / 2)))     # left anchor j -> Y
        B = gXk + hjY - L(j, k)
        A = giX + hjY - L(i, j)
        out.append((X, Y, B, A))
    return out


if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    ntr = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    rng = np.random.default_rng(seed)
    # (1) identity
    err = 0.0
    cnt = 0
    for tr in range(200):
        P = random_config(rng, 3, rng.uniform(0.05, 0.98))
        br = bridges(P, (0, 2), (1, 3))
        if br is None:
            continue
        ch = chiral(P, 0, 1, 2, 3)
        got = sorted((round(b, 9), round(a, 9)) for _, _, b, a in br)
        exp = sorted((round(ch['SSA' + x], 9), round(ch['WM' + y], 9)) for x in 'uv' for y in 'uv')
        err = max(err, max(abs(p[0] - q[0]) + abs(p[1] - q[1]) for p, q in zip(got, exp)))
        cnt += 1
    print(f'(1) chiral identity on {cnt} random configs: max deviation {err:.2e}')
    # (2) 5 parties, uniform chirality rule
    worst = {r: [] for r in itertools.product('uv', 'uv')}
    for tr in range(ntr):
        P = random_config(rng, 5, [0.3, 0.6, 0.9, 0.97][tr % 4])
        C = Config(P, 5)
        LA = LPArr(C)
        ALG_EPS = ALG.EPS
        for rule in worst:
            pos = {}
            ok = True
            for (g, h) in LA.var:
                if (g, h) in pos:
                    continue
                (a, b), (c, d) = g, h
                gg, hh = ((g, h) if a < c else (h, g))
                br = bridges(P, gg, hh)
                if br is None:
                    ok = False; break
                (i, k), (j, l) = gg, hh
                ch = chiral(P, i, j, k, l)
                want = (ch['SSA' + rule[0]], ch['WM' + rule[1]])
                X, Y, _, _ = min(br, key=lambda q: abs(q[2] - want[0]) + abs(q[3] - want[1]))
                # convert to arclength from right anchor at the label-graph cutoff
                Gg, Gh = C.G[gg], C.G[hh]
                sg = math.log(math.tan(X / 2)) - math.log(math.tan(math.asin(ALG_EPS / Gg.R) / 2))
                sh = math.log(math.tan(Y / 2)) - math.log(math.tan(math.asin(ALG_EPS / Gh.R) / 2))
                pos[gg, hh] = sg
                pos[hh, gg] = sh
            if ok:
                worst[rule].append(score_positions(LA, pos))
    for r, v in worst.items():
        v = np.array(v)
        print(f'(2) rule (B,A)={r}: configs {len(v)}, min(mincut-S) = {v.min():+.6f}, fraction failing {np.mean(v < -1e-6):.2f}')
