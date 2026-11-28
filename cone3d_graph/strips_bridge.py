"""Bridge lemma test in d=3: strips in pure Poincare AdS4 on a zigzag slice (see strips_n3.py).

g = gamma_AB (strip surface between lines P0,P2), h = gamma_BC (P1,P3).  The causal shadow of h on g is a band of g
(translation invariant), bounded by two lines X; each is joined to a line Y(X) of h by null generators of h's
null sheets (nearest profile point in h's rest frame).  Symmetrically for g's shadow on h.  The null-bridged
competitors (areas per unit y-length) are compared with S(B), S(ABC), S(A), S(C).
'Bridge lemma': all four null-bridged competitors of every bridge are >= the HRT areas.
Run: python3 -I strips_bridge.py seed ntrials
"""
import sys, math
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import strips_n3 as SN
from strips_n3 import Strip
from ads3_label_graph import random_config


def ordered(S):
    half = len(S.z) // 2
    ip = np.argsort(S.z[:half])            # + branch, right anchor -> tip
    im = half + np.argsort(S.z[half:])[::-1]  # - branch, tip -> left anchor
    return np.concatenate([ip, im])


def rest(S, t, x):
    dt, dx = t - S.tc, x - S.xc
    return S.gam * (dt - S.beta * dx), S.gam * (dx - S.beta * dt)


def bridges(g, h):
    """list of (index along g-order, index along h-order) null-bridged pairs"""
    og, oh = ordered(g), ordered(h)
    out = []
    for A, B, oA, oB, flip in ((g, h, og, oh, False), (h, g, oh, og, True)):
        t, x, z = A.world()
        t, x, z = t[oA], x[oA], z[oA]
        c = B.classify(t, x, z)
        idx = np.where(c == 0)[0]
        if len(idx) == 0:
            return None
        for k in (idx[0], idx[-1]):
            tp, xp = rest(B, t[k], x[k])
            d2 = (xp - B.xp[oB]) ** 2 + (z[k] - B.z[oB]) ** 2
            m = int(np.argmin(d2))
            out.append((m, k) if flip else (k, m))
    return out


def run(P, nb=6000):
    g, h = Strip(P[0], P[2], nb), Strip(P[1], P[3], nb)
    S = {k: Strip(P[int(k[0])], P[int(k[1])], nb).area() for k in ['12', '03', '01', '23']}
    og, oh = ordered(g), ordered(h)
    cg, ch = np.cumsum(g.dA[og]), np.cumsum(h.dA[oh])
    Ag, Ah = cg[-1], ch[-1]
    br = bridges(g, h)
    if br is None:
        return None
    res = []
    for kg, kh in br:
        g_2X = cg[kg]           # from right anchor (P2) to X
        g_0X = Ag - cg[kg]
        h_3Y = ch[kh]           # from right anchor (P3) to Y
        h_1Y = Ah - ch[kh]
        res.append({'B': g_2X + h_1Y - S['12'], 'ABC': g_0X + h_3Y - S['03'],
                    'A': g_0X + h_1Y - S['01'], 'C': g_2X + h_3Y - S['23']})
    ssa = Ag + Ah - S['12'] - S['03']
    wm = Ag + Ah - S['01'] - S['23']
    return res, ssa, wm


if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    ntr = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    rng = np.random.default_rng(seed)
    allmin = []
    for tr in range(ntr):
        P = random_config(rng, 3, [0.3, 0.6, 0.9][tr % 3])
        out = run(P)
        if out is None:
            print('no shadow'); continue
        res, ssa, wm = out
        mins = [min(r.values()) for r in res]
        allmin += mins
        print(f'trial {tr}: SSA slack {ssa:.4f}, WM slack {wm:.4f}; per-bridge (B,ABC,A,C) slacks:',
              [tuple(round(r[k], 4) for k in ('B', 'ABC', 'A', 'C')) for r in res], flush=True)
    print('min bridged slack over all:', min(allmin), ' fraction negative:', np.mean(np.array(allmin) < -1e-3))
