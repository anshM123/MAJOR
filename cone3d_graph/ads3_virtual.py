"""'Virtual crossing' label graph in Poincare AdS3 (zigzag boundary slice).

Refines ads3_label_graph.py: instead of resolving the causal shadow of h on g by a global convention, every
ordered interleaving pair (g,h) gets a virtual crossing point at fraction lam[g,h] of the shadow interval of h on g.
Labels w.r.t. a union W are then parities of the (virtual) inner/outer bits for the geodesics of gamma_W.
This is the most coherent face labelling available: it is the cell graph of a virtual arrangement in which each
interleaving pair crosses exactly once.  We maximise  min_U [mincut(U) - S(U)]  over lam by hill climbing.
If the optimum is < 0 the face-graph approach fails for that configuration (although the cone holds in AdS3).
Run: python3 -I ads3_virtual.py seed ntrials
"""
import sys, math, itertools
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from mincut import mincut
from ads3_label_graph import Geo, unions, endpoints, best_matching, random_config, EPS

NB = 400


class Config:
    def __init__(self, P, n):
        self.n = n
        m = n + 1
        self.UN = unions(n)
        self.G = {(i, j): Geo(P, i, j) for i in range(m) for j in range(i + 1, m)}
        self.L = {k: g.length(EPS) for k, g in self.G.items()}
        self.gam, self.S = {}, {}
        for U in self.UN:
            v, mt = best_matching(endpoints(U, n), self.L)
            self.gam[U] = set(mt)
            self.S[U] = v
        self.used = sorted(set().union(*self.gam.values()))
        self.bins = {}
        self.bit = {}      # (g,h) -> array over bins of g: 1 inner,0 outer, 2 shadow
        self.shadow = {}   # (g,h) -> (idx array of shadow bins, left label, right label)
        for g in self.used:
            mid, w = self.G[g].bins(NB, EPS)
            t, x, z = self.G[g].pts(mid)
            self.bins[g] = w
            for h in self.used:
                if h == g:
                    continue
                H = self.G[h]
                b = H.inner(t, x, z).astype(np.int8)
                sl = H.spacelike(t, x, z)
                b[~sl] = 2
                self.bit[g, h] = b
                idx = np.where(~sl)[0]
                if len(idx):
                    lft = b[idx[0] - 1] if idx[0] > 0 else None
                    rgt = b[idx[-1] + 1] if idx[-1] + 1 < len(b) else None
                    contiguous = (idx[-1] - idx[0] + 1 == len(idx))
                    self.shadow[g, h] = (idx, lft, rgt, contiguous)
        self.pairs = sorted(self.shadow)

    def graph(self, lam):
        UN = self.UN
        vid = {}
        V = lambda lab: vid.setdefault(lab, len(vid))
        edges = {}
        for g in self.used:
            w = self.bins[g]
            nb = len(w)
            bits = {}
            for h in self.used:
                if h == g:
                    continue
                b = self.bit[g, h].copy()
                if (g, h) in self.shadow:
                    idx, l, r, _ = self.shadow[g, h]
                    if l is None: l = r
                    if r is None: r = l
                    k = int(round(lam.get((g, h), 0.5) * len(idx)))
                    b[idx[:k]] = l
                    b[idx[k:]] = r
                bits[h] = b
            # labels per union
            lin = np.zeros((nb, len(UN)), dtype=np.int8)
            lout = np.zeros((nb, len(UN)), dtype=np.int8)
            for a, U in enumerate(UN):
                par = np.zeros(nb, dtype=np.int64)
                for h in self.gam[U]:
                    if h != g:
                        par += bits[h]
                if g in self.gam[U]:
                    lin[:, a] = (par + 1) % 2
                    lout[:, a] = par % 2
                else:
                    lin[:, a] = par % 2
                    lout[:, a] = par % 2
            for k in range(nb):
                e = tuple(sorted((V(tuple(lin[k])), V(tuple(lout[k])))))
                edges[e] = edges.get(e, 0.0) + w[k]
        n = self.n
        party = [V(tuple(int(i in U) for U in UN)) for i in range(n)]
        Ov = V(tuple(0 for U in UN))
        return vid, edges, party, Ov

    def score(self, lam, detail=False):
        vid, edges, party, Ov = self.graph(lam)
        worst = math.inf
        bad = []
        for U in self.UN:
            val, _ = mincut(len(vid), edges, [party[i] for i in U], [party[i] for i in range(self.n) if i not in U] + [Ov])
            d = val - self.S[U]
            worst = min(worst, d)
            if d < -1e-6:
                bad.append((''.join('ABCDE'[i] for i in sorted(U)), round(d, 4)))
        return (worst, bad) if detail else worst


def optimise(C, rng, iters=300):
    lam = {p: 0.5 for p in C.pairs}
    best = C.score(lam)
    for it in range(iters):
        trial = dict(lam)
        for p in rng.choice(len(C.pairs), size=min(3, len(C.pairs)), replace=False):
            key = C.pairs[p]
            trial[key] = float(np.clip(trial[key] + rng.normal(0, 0.3), 0, 1)) if rng.random() < 0.7 else float(rng.random())
        s = C.score(trial)
        if s >= best:
            best, lam = s, trial
        if best > -1e-9:
            break
    return best, lam


if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    ntr = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    iters = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    rng = np.random.default_rng(seed)
    n = 5
    for tr in range(ntr):
        slope = [0.1, 0.3, 0.6, 0.9][tr % 4]
        P = random_config(rng, n, slope)
        C = Config(P, n)
        nc = sum(1 for p in C.pairs if not C.shadow[p][3])
        s0 = C.score({p: 0.5 for p in C.pairs}, detail=True)
        best, lam = optimise(C, rng, iters)
        print(f'trial {tr} slope {slope}: {len(C.pairs)} shadowed ordered pairs ({nc} non-contiguous); '
              f'lam=1/2 worst {s0[0]:.4f} {s0[1][:5]}; optimised worst {best:.4f}', flush=True)
