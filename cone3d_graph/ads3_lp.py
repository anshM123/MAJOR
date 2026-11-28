"""Exact LP (cutting planes) for coherent virtual arrangements of the HRT geodesics in AdS3 (zigzag slice).

A coherent virtual arrangement = for every ordered interleaving pair (g,h) a crossing position s[g,h] on g
(regulated arc length from g's right anchor, theta=0).  Bits of g w.r.t. h flip at s[g,h]; all other bits are fixed by
nesting.  The cell graph of the arrangement has an edge for each segment of each geodesic.
For a FIXED order of the crossings along every geodesic, every cut weight is linear in s, so
        t* = max_s min_X [ mincut_X(s) - S(X) ]
is an LP, solved here by cutting planes (scipy HiGHS).  t* >= 0  <=>  a coherent virtual arrangement with that
order realises the HRT vector exactly.
Modes:  'free'   : positions anywhere on g, consistent with the order
        'shadow' : s[g,h] restricted to the causal shadow of h on g (the spacetime-local choice)
Run: python3 -I ads3_lp.py seed ntrials
"""
import sys, math
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from mincut import mincut
from ads3_label_graph import random_config
from ads3_virtual import Config


def interleave(g, h):
    (i, j), (k, l) = g, h
    if i < k < j < l:
        return 'out->in'
    if k < i < l < j:
        return 'in->out'
    return None


def const_bit(g, h):
    (i, j), (k, l) = g, h
    return 1 if (k <= i and j <= l) else 0   # g nested inside h (shared anchors count as nested)


class LPArr:
    def __init__(self, C):
        self.C = C
        self.var = {}
        self.cross = {}
        for g in C.used:
            self.cross[g] = [h for h in C.used if h != g and interleave(g, h)]
            for h in self.cross[g]:
                self.var[g, h] = len(self.var)
        self.nv = len(self.var)
        self.Lg = {g: float(C.bins[g].sum()) for g in C.used}
        # shadow intervals in arclength
        self.shint = {}
        for g in C.used:
            w = C.bins[g]
            cum = np.concatenate([[0], np.cumsum(w)])
            for h in self.cross[g]:
                if (g, h) in C.shadow:
                    idx = C.shadow[g, h][0]
                    self.shint[g, h] = (cum[idx[0]], cum[idx[-1] + 1])
                else:
                    # no shadow: true crossing (cannot happen generically) -> locate flip
                    b = C.bit[g, h]
                    k = int(np.argmax(b != b[0]))
                    self.shint[g, h] = (cum[k], cum[k])

    def initial(self):
        return {k: 0.5 * (self.shint[k][0] + self.shint[k][1]) for k in self.var}

    def structure(self, order):
        """order[g] = list of h in crossing order. Returns vertices, edges as linear forms."""
        C = self.C
        UN = C.UN
        vid = {}
        V = lambda lab: vid.setdefault(lab, len(vid))
        edges = {}   # (u,v) -> [const, {var: coef}]
        for g in C.used:
            seq = order[g]
            bits = {}
            for h in C.used:
                if h == g:
                    continue
                kind = interleave(g, h)
                bits[h] = (1 if kind == 'out->in' else 0) if kind else const_bit(g, h)  # arclength runs from the RIGHT anchor j (theta=0)
            # segments 0..len(seq)
            for a in range(len(seq) + 1):
                if a > 0:
                    h = seq[a - 1]
                    bits[h] = 1 - bits[h]
                lin, lout = [], []
                for U in UN:
                    par = sum(bits[h] for h in C.gam[U] if h != g)
                    if g in C.gam[U]:
                        lin.append((par + 1) % 2); lout.append(par % 2)
                    else:
                        lin.append(par % 2); lout.append(par % 2)
                e = tuple(sorted((V(tuple(lin)), V(tuple(lout)))))
                form = edges.setdefault(e, [0.0, {}])
                # weight = s_end - s_start
                if a < len(seq):
                    form[1][self.var[g, seq[a]]] = form[1].get(self.var[g, seq[a]], 0.0) + 1
                else:
                    form[0] += self.Lg[g]
                if a > 0:
                    form[1][self.var[g, seq[a - 1]]] = form[1].get(self.var[g, seq[a - 1]], 0.0) - 1
        n = C.n
        party = [V(tuple(int(i in U) for U in UN)) for i in range(n)]
        Ov = V(tuple(0 for U in UN))
        return vid, edges, party, Ov

    def solve(self, order, mode='free', maxit=200, tol=1e-7):
        C = self.C
        vid, edges, party, Ov = self.structure(order)
        nv = self.nv
        # LP variables: s (nv) and t
        A, b = [], []
        bounds = []
        inv = {v: k for k, v in self.var.items()}
        for k in range(nv):
            g, h = inv[k]
            if mode == 'shadow':
                lo, hi = self.shint[g, h]
                bounds.append((lo, hi))
            else:
                bounds.append((0.0, self.Lg[g]))
        bounds.append((None, 1.0))
        for g in C.used:
            seq = order[g]
            for a in range(len(seq) - 1):
                row = np.zeros(nv + 1)
                row[self.var[g, seq[a]]] = 1; row[self.var[g, seq[a + 1]]] = -1
                A.append(row); b.append(0.0)
        cuts = []
        s = np.array([self.initial()[inv[k]] for k in range(nv)])
        if mode == 'shadow':
            s = np.clip(s, [bd[0] for bd in bounds[:-1]], [bd[1] for bd in bounds[:-1]])
        tLP = None
        for it in range(maxit):
            w = {e: f[0] + sum(c * s[v] for v, c in f[1].items()) for e, f in edges.items()}
            if min(w.values()) < -1e-9:
                pass
            worst = math.inf
            new = 0
            for X in C.UN:
                val, side = mincut(len(vid), {e: max(x, 0.0) for e, x in w.items()}, [party[i] for i in X],
                                   [party[i] for i in range(C.n) if i not in X] + [Ov])
                d = val - C.S[X]
                worst = min(worst, d)
                if tLP is None or d < tLP - tol:
                    row = np.zeros(nv + 1)
                    const = 0.0
                    for e, f in edges.items():
                        if (e[0] in side) != (e[1] in side):
                            const += f[0]
                            for v, c in f[1].items():
                                row[v] += c
                    # t - (row.s + const - S) <= 0
                    r = -row; r[nv] = 1.0
                    A.append(r); b.append(const - C.S[X])
                    new += 1
            if new == 0:
                return worst, s
            # edge weights nonnegative
            Aw = []
            bw = []
            for e, f in edges.items():
                row = np.zeros(nv + 1)
                for v, c in f[1].items():
                    row[v] -= c
                Aw.append(row); bw.append(f[0])
            cobj = np.zeros(nv + 1); cobj[nv] = -1
            res = linprog(cobj, A_ub=np.array(A + Aw), b_ub=np.array(b + bw), bounds=bounds, method='highs')
            if res.status != 0:
                return None, None
            s = res.x[:nv]
            tLP = res.x[nv]
        return worst, s


def order_from(pos, LA):
    return {g: sorted(LA.cross[g], key=lambda h: pos[g, h]) for g in LA.C.used}


if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    ntr = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    rng = np.random.default_rng(seed)
    n = 5
    for tr in range(ntr):
        slope = [0.3, 0.6, 0.9, 0.97][tr % 4]
        P = random_config(rng, n, slope)
        C = Config(P, n)
        LA = LPArr(C)
        pos = LA.initial()
        o = order_from(pos, LA)
        th, _ = LA.solve(o, 'shadow')
        tf, sf = LA.solve(o, 'free')
        # try a few random reorderings for 'free' if negative
        best_free = tf
        if tf is not None and tf < -1e-6:
            for k in range(20):
                pos2 = {key: v + rng.normal(0, 0.5) for key, v in pos.items()}
                t2, _ = LA.solve(order_from(pos2, LA), 'free')
                if t2 is not None:
                    best_free = max(best_free, t2)
        print(f'trial {tr} slope {slope}: shadow-restricted t* = {th:.5f}   free (shadow order) t* = {tf:.5f}   '
              f'free best over orders = {best_free:.5f}', flush=True)
