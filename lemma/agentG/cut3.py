"""Agent G: three-replica certificates with only PARTIAL site symmetry, to test "transfer"/product-law
recursions.  A recursion that appends one site with a one-site factor produces certificates

        Y_{n} = sum_i  G_i (x) R_i ,   G_i >= 0 on sites 1..n-1,  R_i >= 0 on site n,

i.e. Y separable across the cut (1..n-1 | n) in the per-site multiplicity spaces.  We test the weaker
PPT-across-the-cut condition in the DUAL (certificate) SDP:

   max t  s.t.  Q_n |z|^2 - t |z|^6 = sum_lam <Y_lam, G_lam(z)>  mod (z^T z),  Y_lam >= 0 [, Y_lam^Gamma >= 0]

with G_lam the O(3)^n-twirled Gram of psi = z (x) z (x) zbar (F's charge-1 block, full multiplicity
space, no replica reduction), site symmetry only inside the given groups.

usage: python3 cut3.py n groups mode [obj]
  groups e.g. 012,3      mode in {none, cut, all}    obj in {Qm, Qp}
"""
import sys, itertools, time
import numpy as np
sys.path.insert(0, '/home/user/MAJOR/lemma/agentF')
from rep3 import MATCH, MIDX, NM, GT, ID, iso_zero_mask, DIAG2SLOT, WB, JORDER, MULT
from math import prod


class CutRelax:
    def __init__(self, n, groups, verbose=True):
        self.n, self.groups = n, groups
        t0 = time.time()
        T = np.array(list(itertools.product(range(NM), repeat=n)), dtype=np.int64)
        w = NM ** np.arange(n)[::-1]
        best = None
        for g in range(GT.shape[0]):
            U = GT[g][T]
            for G in groups:
                U[:, G] = np.sort(U[:, G], axis=1)
            code = U @ w
            best = code if best is None else np.minimum(best, code)
        uniq, inv = np.unique(best, return_inverse=True)
        self.norb = len(uniq)
        self.inv = inv
        self.w = w
        zero = iso_zero_mask(T)
        zorb = np.zeros(self.norb, bool); zorb[inv[zero]] = True
        self.zero = zorb
        self.norm = self.orbit_of([ID] * n)
        A_in = MIDX[((0, 4), (1, 3), (2, 5))]
        B_in = MIDX[((0, 1), (2, 5), (3, 4))]
        self.objm = np.zeros(self.norb); self.objp = np.zeros(self.norb)
        for r in range(n + 1):
            for K in itertools.combinations(range(n), r):
                cf = (-0.5) ** (n - r) / 2
                tA = [A_in if s in K else ID for s in range(n)]
                tB = [B_in if s in K else ID for s in range(n)]
                self.objm[self.orbit_of(tA)] += cf; self.objm[self.orbit_of(tB)] -= cf
                self.objp[self.orbit_of(tA)] += cf; self.objp[self.orbit_of(tB)] += cf
        if verbose:
            print('n=%d groups=%s: %d orbits (%d iso-zero) %.1fs' % (n, groups, self.norb, zorb.sum(),
                                                                     time.time() - t0), flush=True)
        self.build(T, verbose)

    def orbit_of(self, t):
        return self.inv[np.array(t) @ self.w]

    def lams(self):
        per = [list(itertools.combinations_with_replacement(JORDER, len(G))) for G in self.groups]
        for combo in itertools.product(*per):
            lam = [None] * self.n
            for G, c in zip(self.groups, combo):
                for s, j in zip(G, c):
                    lam[s] = j
            yield tuple(lam)

    def build(self, T, verbose):
        n = self.n
        t0 = time.time()
        rowid, CM = {}, []
        for j in JORDER:
            m = MULT[j]
            for k in range(m):
                for i in range(m):
                    rowid[(j, k, i)] = len(CM); CM.append(WB[j][2][k, i])
        CM = np.array(CM)
        orb = self.inv[DIAG2SLOT['zzzb'][T] @ self.w]
        Tt = np.zeros((NM ** n, self.norb))
        Tt[np.arange(NM ** n), orb] = 1.0
        Tt = Tt.reshape([NM] * n + [self.norb])
        for s in range(n):
            Tt = np.tensordot(CM, Tt, axes=([1], [s]))
            Tt = np.moveaxis(Tt, 0, s)
        self.blocks = []
        for lam in self.lams():
            ms = [MULT[j] for j in lam]
            size = prod(ms)
            idxs = list(itertools.product(*[range(m) for m in ms]))
            pairs, sel = [], []
            for a in range(size):
                for c in range(a, size):
                    i, k = idxs[a], idxs[c]
                    sel.append(tuple(rowid[(lam[s], k[s], i[s])] for s in range(n)))
                    pairs.append((a, c))
            rows = Tt[tuple(np.array(sel).T)]
            self.blocks.append((lam, ms, size, pairs, rows))
        if verbose:
            print('  %d blocks, max size %d, %.1fs' % (len(self.blocks), max(b[2] for b in self.blocks),
                                                     time.time() - t0), flush=True)

    def gram(self, x, blk):
        lam, ms, size, pairs, rows = blk
        G = np.zeros((size, size))
        v = rows @ x
        for (a, c), val in zip(pairs, v):
            G[a, c] = G[c, a] = val
        return G


def dual(R, obj, mode='none', cut_sites=None, solver='CLARABEL', verbose=False):
    """mode none: Y >= 0;  cut: also Y^{Gamma_C} >= 0 for C = cut_sites;  all: Gamma on every single site."""
    import cvxpy as cp
    t = cp.Variable()
    expr = 0
    cons = []
    for (lam, ms, size, pairs, rows) in R.blocks:
        Y = cp.Variable((size, size), symmetric=True)
        cons.append(Y >> 0)
        ia = np.array([p[0] for p in pairs]); ic = np.array([p[1] for p in pairs])
        wgt = np.where(ia == ic, 1.0, 2.0)
        yv = Y[ia, ic]
        expr = expr + rows.T @ cp.multiply(wgt, yv)
        if size > 1:
            if mode == 'cut':
                sets = [cut_sites]
            elif mode == 'all':
                sets = [[s] for s in range(R.n)]
            else:
                sets = []
            import os
            pj = os.environ.get('PPTJ')
            for C in sets:
                if all(ms[s] == 1 for s in C):
                    continue
                if pj is not None and str(lam[C[-1]]) not in pj:
                    continue
                cons.append(ptrans(Y, ms, C) >> 0)
    import os
    nz = ~R.zero if not os.environ.get('NOISO') else np.ones(R.norb, bool)
    e = np.zeros(R.norb); e[R.norm] = 1
    cons.append((expr + t * e)[nz] == obj[nz])
    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver=solver, verbose=verbose)
    return prob.value, prob.status


def ptrans(Y, ms, C):
    """partial transpose of the (size x size) expression Y on the tensor factors in C."""
    import cvxpy as cp
    n = len(ms)
    size = prod(ms)
    idxs = list(itertools.product(*[range(m) for m in ms]))
    pos = {ix: a for a, ix in enumerate(idxs)}
    # permutation matrix approach: (Y^Gamma)[a,c] = Y[a', c'] with the C-components of a and c swapped
    rows, cols = [], []
    for a, ia in enumerate(idxs):
        for c, ic in enumerate(idxs):
            na = tuple(ic[s] if s in C else ia[s] for s in range(n))
            nc = tuple(ia[s] if s in C else ic[s] for s in range(n))
            rows.append(pos[na] * size + pos[nc]); cols.append(a * size + c)
    import scipy.sparse as sp
    Pm = sp.csr_matrix((np.ones(len(rows)), (cols, rows)), shape=(size * size, size * size))
    v = cp.vec(Y, order='C')
    return cp.reshape(Pm @ v, (size, size), order='C')


if __name__ == '__main__':
    n = int(sys.argv[1])
    groups = [[int(c) for c in G] for G in sys.argv[2].split(',')]
    mode = sys.argv[3] if len(sys.argv) > 3 else 'none'
    which = sys.argv[4] if len(sys.argv) > 4 else 'Qm'
    R = CutRelax(n, groups)
    if '--validate' in sys.argv:
        sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
        from lib import rand_z, isotropize, Q_def
        rng = np.random.default_rng(1)
        perms = list(itertools.permutations(range(n)))
        z = isotropize(rand_z(n, rng))
        # moments by direct contraction for one representative per orbit
        reps = {}
        T = np.array(list(itertools.product(range(NM), repeat=n)))
        for idx in range(T.shape[0]):
            o = R.inv[idx]
            if o not in reps: reps[o] = T[idx]
        gperms = [p for p in itertools.permutations(range(n)) if all(sorted(p[s] for s in G) == sorted(G) for G in groups)]
        x = np.zeros(R.norb)
        L = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOP'
        for o, tt in reps.items():
            lab, li = {}, 0
            for s in range(n):
                for (p, q) in MATCH[tt[s]]:
                    lab[(s, p)] = L[li]; lab[(s, q)] = L[li]; li += 1
            subs = [''.join(lab[(s, p)] for s in range(n)) for p in range(6)]
            for p in gperms:
                Z = np.transpose(z.reshape([3] * n), p)
                ops = [Z, Z, Z, Z.conj(), Z.conj(), Z.conj()]
                x[o] += np.real(np.einsum(','.join(subs) + '->', *ops, optimize='greedy')) / len(gperms)
        print('validate: obj-Q %.2e  min eig %.2e  iso %.2e' % (R.objm @ x - Q_def(z, n),
              min(np.linalg.eigvalsh(R.gram(x, b)).min() for b in R.blocks), np.abs(x[R.zero]).max()))
    obj = R.objm if which == 'Qm' else R.objp
    t0 = time.time()
    val, st = dual(R, obj, mode, cut_sites=groups[-1])
    print('n=%d groups=%s mode=%s obj=%s : t* = %.6e (%s) %.0fs' % (n, sys.argv[2], mode, which, val, st,
                                                                   time.time() - t0), flush=True)
