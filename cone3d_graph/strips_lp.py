"""d=3 test of coherent virtual arrangements: strips in pure AdS4 on a zigzag slice, 5 parties.

Same LP as ads3_lp.py, with the HRT pieces = boosted strip surfaces (areas per unit y-length), matching formula
for unions, causal shadows computed in each surface's rest frame (strips_n3.Strip.classify).
Also reports the naive wedge-label graph (conventions C0/C1) for comparison.
Run: python3 -I strips_lp.py seed ntrials
"""
import sys, math, itertools
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import strips_n3 as SN
from strips_n3 import Strip
from strips_bridge import ordered
from ads3_label_graph import unions, endpoints, best_matching, random_config
from ads3_lp import LPArr, order_from
from mincut import mincut

NB = 1200


class StripConfig:
    def __init__(self, P, n):
        self.n = n
        m = n + 1
        self.UN = unions(n)
        self.G = {(i, j): Strip(P[i], P[j], NB) for i in range(m) for j in range(i + 1, m)}
        self.L = {k: g.area() for k, g in self.G.items()}
        self.gam, self.S = {}, {}
        for U in self.UN:
            v, mt = best_matching(endpoints(U, n), self.L)
            self.gam[U] = set(mt)
            self.S[U] = v
        self.used = sorted(set().union(*self.gam.values()))
        self.bins, self.bit, self.shadow = {}, {}, {}
        for g in self.used:
            G = self.G[g]
            o = ordered(G)
            t, x, z = G.world()
            t, x, z = t[o], x[o], z[o]
            self.bins[g] = G.dA[o]
            for h in self.used:
                if h == g:
                    continue
                c = self.G[h].classify(t, x, z)
                b = np.where(c == 1, 1, np.where(c == -1, 0, 2)).astype(np.int8)
                self.bit[g, h] = b
                idx = np.where(b == 2)[0]
                if len(idx):
                    self.shadow[g, h] = (idx, None, None, idx[-1] - idx[0] + 1 == len(idx))

    def naive(self, conv):
        UN = self.UN
        vid = {}
        V = lambda lab: vid.setdefault(lab, len(vid))
        edges = {}
        for g in self.used:
            w = self.bins[g]
            for k in range(len(w)):
                lin, lout = [], []
                for U in UN:
                    bs = [self.bit[g, h][k] for h in self.gam[U] if h != g]
                    if 2 in bs:
                        lab = 0 if conv == 'C0' else 1
                        lin.append(lab); lout.append(lab); continue
                    par = sum(bs)
                    if g in self.gam[U]:
                        lin.append((par + 1) % 2); lout.append(par % 2)
                    else:
                        lin.append(par % 2); lout.append(par % 2)
                e = tuple(sorted((V(tuple(lin)), V(tuple(lout)))))
                edges[e] = edges.get(e, 0.0) + w[k]
        party = [V(tuple(int(i in U) for U in UN)) for i in range(self.n)]
        Ov = V(tuple(0 for U in UN))
        worst = math.inf
        for X in UN:
            val, _ = mincut(len(vid), edges, [party[i] for i in X], [party[i] for i in range(self.n) if i not in X] + [Ov])
            worst = min(worst, val - self.S[X])
        return worst


if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    ntr = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    rng = np.random.default_rng(seed)
    for tr in range(ntr):
        P = random_config(rng, 5, [0.3, 0.6, 0.9][tr % 3])
        C = StripConfig(P, 5)
        LA = LPArr(C)
        o = order_from(LA.initial(), LA)
        ts, _ = LA.solve(o, 'shadow')
        tf, _ = LA.solve(o, 'free')
        print(f'trial {tr} slope {[0.3,0.6,0.9][tr%3]}: {len(LA.var)} linked ordered pairs; naive C0 {C.naive("C0"):+.4f} '
              f'C1 {C.naive("C1"):+.4f}; coherent LP shadow-restricted t* = {ts:+.6f}, free t* = {tf:+.6f}', flush=True)
