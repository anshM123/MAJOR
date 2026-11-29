"""Agent G: FOUR-replica (degree-8) O(3)^n-twirled moment relaxation.

Moment variables: x[o] = L(t) for orbits o of n-tuples of 8-slot matchings under S_n x S4 x S4 x conj.
Linear constraints:
  * normalisation L(|z|^8) = 1;
  * d = 3 relations (Lambda^4 C^3 = 0): sum_d r_d L(d, t') = 0 for r in the 14-dim relation space and t'
    over orbit representatives of (n-1)-tuples (sufficient by H x S_n invariance);
  * optional isotropy zeros.
PSD blocks: Gram of psi_beta (beta in zzzz, zzzb, zzbb), per sorted lambda in {0..4}^n, compressed to the
replica-symmetric subspace and then split by the stabiliser Stab(lambda) < S_n into Gelfand-Tsetlin
"first-component" blocks (Jucys-Murphy joint eigenspaces of the row tableau of each shape).
"""
import numpy as np, itertools, time, sys, os, pickle
from math import prod
from site4 import NM, GT, ID, MATCH, MIDX, POSMAP, act, build_site
from orbits4 import Orb, multisets, orbit_table

HERE = os.path.dirname(os.path.abspath(__file__))
JO = [4, 3, 2, 1, 0]


def site_data():
    fn = os.path.join(HERE, 'site4_data.pkl')
    if os.path.exists(fn):
        return pickle.load(open(fn, 'rb'))
    DOPS, S, REL, WB = build_site()
    rowid, CM = {}, []
    for j in JO:
        m = WB[j][0]
        for k in range(m):
            for i in range(m):
                rowid[(j, k, i)] = len(CM); CM.append(WB[j][2][k, i])
    CM = np.array(CM)  # (91 rows (j,k,i), 91 cols = diagrams S)

    def perm_op(p):
        P = np.zeros((81, 81))
        for idx in itertools.product(range(3), repeat=4):
            new = tuple(idx[p[r]] for r in range(4))
            P[np.ravel_multi_index(new, (3,) * 4), np.ravel_multi_index(idx, (3,) * 4)] = 1
        return P

    def mrep(P):
        return {j: np.array([[np.trace(WB[j][1][i][k] @ P) / (2 * j + 1) for i in range(WB[j][0])]
                             for k in range(WB[j][0])]) for j in WB}
    rgroups = {'zzzz': list(itertools.permutations(range(4))),
               'zzzb': [p + (3,) for p in itertools.permutations(range(3))],
               'zzbb': [(0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2)]}
    reps = {b: [mrep(perm_op(p)) for p in g] for b, g in rgroups.items()}
    MULT = {j: WB[j][0] for j in WB}
    data = dict(S=S, REL=REL, CM=CM, rowid=rowid, reps=reps, MULT=MULT)
    pickle.dump(data, open(fn, 'wb'))
    return data


SD = site_data()
S, REL, CM, ROWID, REPS, MULT = SD['S'], SD['REL'], SD['CM'], SD['rowid'], SD['reps'], SD['MULT']
SLOT = {b: np.array([act(POSMAP[b], d) for d in S]) for b in POSMAP}   # S-index -> slot matching


def rep_sym_basis(b, lam):
    Pj = None
    for rep in REPS[b]:
        M = np.ones((1, 1))
        for j in lam:
            M = np.kron(M, rep[j])
        Pj = M if Pj is None else Pj + M
    Pj /= len(REPS[b])
    Pj = 0.5 * (Pj + Pj.T)
    w, V = np.linalg.eigh(Pj)
    return V[:, w > 0.5]


def factor_perm(ms, perm):
    """permutation matrix of tensor factors: (P v)[i_{perm^-1}] ... maps e_{i_1..i_n} -> e_{i_perm(1)..}"""
    size = prod(ms)
    idxs = list(itertools.product(*[range(m) for m in ms]))
    pos = {ix: a for a, ix in enumerate(idxs)}
    P = np.zeros((size, size))
    for a, ix in enumerate(idxs):
        P[pos[tuple(ix[perm[s]] for s in range(len(ms)))], a] = 1
    return P


def partitions(k):
    if k == 0:
        yield ()
        return
    def rec(k, mx):
        if k == 0:
            yield ()
            return
        for p in range(min(k, mx), 0, -1):
            for rest in rec(k - p, p):
                yield (p,) + rest
    yield from rec(k, k)


def gt_blocks(V, ms, lam):
    """Split range(V) (Stab(lam)-invariant) into GZ first-component spaces.  Returns list of (label, W)."""
    n = len(lam)
    groups = []
    s = 0
    while s < n:
        t = s
        while t + 1 < n and lam[t + 1] == lam[s]:
            t += 1
        groups.append(list(range(s, t + 1))); s = t + 1
    r = V.shape[1]
    # JM operators per group
    JM = []  # list per group of list of r x r matrices
    for G in groups:
        ops = []
        for i in range(1, len(G)):
            X = np.zeros((r, r))
            for j in range(i):
                perm = list(range(n)); perm[G[i]], perm[G[j]] = perm[G[j]], perm[G[i]]
                X += V.T @ factor_perm(ms, perm) @ V
            ops.append(X)
        JM.append(ops)
    out = []
    for shapes in itertools.product(*[list(partitions(len(G))) for G in groups]):
        # contents of the row-reading tableau, boxes in order 1..k
        stack = []
        for G, sh, ops in zip(groups, shapes, JM):
            cont = []
            for row, L in enumerate(sh):
                for col in range(L):
                    cont.append(col - row)
            # box i (0-based) has content cont[i]; JM X_{i} for i >= 1
            for i, X in enumerate(ops):
                stack.append(X - cont[i + 1] * np.eye(r))
        if stack:
            A = np.vstack(stack)
            u, sv, vt = np.linalg.svd(A)
            null = vt[np.sum(sv > 1e-8):].T if len(sv) == r else vt[np.sum(sv > 1e-8):].T
            # robust nullspace
            _, sv2, vt2 = np.linalg.svd(A, full_matrices=True)
            rank = int(np.sum(sv2 > 1e-8))
            null = vt2[rank:].T
        else:
            null = np.eye(r)
        if null.shape[1]:
            out.append((shapes, V @ null))
    def hook_dim(sh):
        from math import factorial
        k = sum(sh); h = 1
        for i, L in enumerate(sh):
            for j in range(L):
                arm = L - j - 1; leg = sum(1 for i2 in range(i + 1, len(sh)) if sh[i2] > j)
                h *= arm + leg + 1
        return factorial(k) // h
    tot = sum(W.shape[1] * prod(hook_dim(sh) for sh in shapes) for shapes, W in out)
    assert tot == r, (tot, r)
    return out


class Relax4:
    def __init__(self, n, btypes=('zzzz', 'zzzb', 'zzbb'), lam_filter=None, verbose=True, chunk=None,
                 cache=True):
        self.n = n
        t0 = time.time()
        fn = os.path.join(HERE, 'orb4_n%d.npz' % n)
        if os.path.exists(fn):
            d = np.load(fn)
            self.orb = Orb.__new__(Orb)
            self.orb.n = n; self.orb.codes = d['codes']; self.orb.uniq = d['uniq']; self.orb.inv = d['inv']
            self.orb.norb = len(d['uniq']); self.orb.w = (NM ** np.arange(n)[::-1]).astype(np.int64)
        else:
            self.orb = Orb(n, verbose)
        self.norb = self.orb.norb
        if verbose:
            print('n=%d: %d orbits (%.1fs)' % (n, self.norb, time.time() - t0), flush=True)
        self.linear_data(verbose)
        self.blocks = []
        for b in btypes:
            cf = os.path.join(HERE, 'blocks4_n%d_%s.pkl' % (n, b))
            if cache and os.path.exists(cf):
                bl = pickle.load(open(cf, 'rb'))
            else:
                bl = self.build_blocks(b, verbose, chunk)
                if cache and n >= 4:
                    pickle.dump(bl, open(cf, 'wb'), protocol=4)
            if lam_filter is not None:
                bl = [x for x in bl if lam_filter(x)]
            self.blocks += bl
        if verbose and self.blocks:
            print('  %d PSD blocks, max %d, total svec %d (%.1fs)' % (
                len(self.blocks), max(x[3] for x in self.blocks),
                sum(x[3] * (x[3] + 1) // 2 for x in self.blocks), time.time() - t0), flush=True)

    # ---------------- linear data ----------------
    def linear_data(self, verbose):
        n = self.n
        cfn = os.path.join(HERE, 'lin4_n%d.npz' % n)
        if n >= 4 and os.path.exists(cfn):
            d = np.load(cfn)
            self.norm, self.zero, self.objm, self.objp, self.Rel = int(d['norm']), d['zero'], d['objm'], d['objp'], d['Rel']
            return
        self._linear_data(verbose)
        if n >= 4:
            np.savez(cfn, norm=self.norm, zero=self.zero, objm=self.objm, objp=self.objp, Rel=self.Rel)

    def _linear_data(self, verbose):
        n = self.n
        self.norm = int(self.orb.of([ID] * n)[0])
        # isotropy-zero orbits: test on canonical multisets
        pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (4, 5), (4, 6), (4, 7), (5, 6), (5, 7), (6, 7)]
        has = np.array([[p in MATCH[mi] for mi in range(NM)] for p in pairs])
        reps = self.reps()
        zero = np.zeros(self.norb, bool)
        for k in range(len(pairs)):
            zero |= np.all(has[k][reps], axis=1)
        self.zero = zero
        # objectives Q^-|z|^4 and Q^+|z|^4
        A_in = MIDX[((0, 5), (1, 4), (2, 6), (3, 7))]
        B_in = MIDX[((0, 1), (2, 6), (3, 7), (4, 5))]
        self.objm = np.zeros(self.norb); self.objp = np.zeros(self.norb)
        for r in range(n + 1):
            for K in itertools.combinations(range(n), r):
                cf = (-0.5) ** (n - r) / 2
                oA = self.orb.of([A_in if s in K else ID for s in range(n)])[0]
                oB = self.orb.of([B_in if s in K else ID for s in range(n)])[0]
                self.objm[oA] += cf; self.objm[oB] -= cf
                self.objp[oA] += cf; self.objp[oB] += cf
        # relations
        t0 = time.time()
        if n == 1:
            ctx = [()]
        else:
            Mo, co, uo, io = orbit_table(n - 1, verbose=False)
            _, first = np.unique(io, return_index=True)
            ctx = [tuple(Mo[f]) for f in first]
        rows, cols, vals = [], [], []
        ri = 0
        nzR = [np.where(np.abs(r) > 1e-12)[0] for r in REL]
        for c in ctx:
            T = np.array([(d,) + tuple(c) for d in range(NM)])
            o = self.orb.of(T)
            for k, r in enumerate(REL):
                acc = {}
                for d in nzR[k]:
                    acc[o[d]] = acc.get(o[d], 0.0) + r[d]
                for oo, v in acc.items():
                    if abs(v) > 1e-12:
                        rows.append(ri); cols.append(oo); vals.append(v)
                ri += 1
        import scipy.sparse as sp
        Rm = sp.csr_matrix((vals, (rows, cols)), shape=(ri, self.norb))
        # orthonormal row basis via dense QR of R^T R
        G = (Rm.T @ Rm).toarray()
        w, U = np.linalg.eigh(G)
        keep = w > 1e-9 * max(1, w.max())
        self.Rel = U[:, keep].T   # (rank, norb) orthonormal rows spanning the relation constraints
        if verbose:
            print('  relations: %d contexts, rank %d -> %d free moment parameters (%.1fs)' % (
                len(ctx), self.Rel.shape[0], self.norb - self.Rel.shape[0], time.time() - t0), flush=True)

    def reps(self):
        """a canonical representative multiset for each orbit"""
        if not hasattr(self, '_reps'):
            _, first = np.unique(self.orb.inv, return_index=True)
            M = None
            # rebuild multisets lazily (needed only here)
            Mall = multisets(self.n)
            self._reps = Mall[first].astype(np.int64)
        return self._reps

    # ---------------- PSD blocks ----------------
    def build_blocks(self, b, verbose, chunk=None):
        n = self.n
        t0 = time.time()
        NS = len(S)
        # orbit label of every S^n tuple (position diagrams -> slots)
        lab = np.empty(NS ** n, np.int32)
        step = NS ** max(0, n - 1)
        for c0 in range(NS):
            T = np.array(list(itertools.product(*([[c0]] + [range(NS)] * (n - 1)))), dtype=np.int64)
            lab[c0 * step:(c0 + 1) * step] = self.orb.of(SLOT[b][T])
        order = np.argsort(lab, kind='stable')
        bounds = np.searchsorted(lab[order], np.arange(self.norb + 1))
        # lambda list and compressions
        info = []
        for lam in itertools.combinations_with_replacement(JO, n):
            ms = [MULT[j] for j in lam]
            V = rep_sym_basis(b, lam)
            if V.shape[1] == 0:
                continue
            for shapes, W in gt_blocks(V, ms, lam):
                sel = [np.array([ROWID[(j, k, i)] for k in range(MULT[j]) for i in range(MULT[j])]) for j in lam]
                info.append((lam, ms, shapes, W, sel))
        out = [np.zeros((W.shape[1] * (W.shape[1] + 1) // 2, self.norb)) for (_, _, _, W, _) in info]
        if chunk is None:
            chunk = max(1, int(3e7 // (NS ** n)))
        for c0 in range(0, self.norb, chunk):
            cs = list(range(c0, min(self.norb, c0 + chunk)))
            Tt = np.zeros((NS ** n, len(cs)))
            for ci, o in enumerate(cs):
                Tt[order[bounds[o]:bounds[o + 1]], ci] = 1.0
            sh = [NS] * n + [len(cs)]
            for s in range(n):
                Tt = (CM @ Tt.reshape(NS, -1)).reshape(sh)
                Tt = np.moveaxis(Tt, 0, n - 1).copy() if n > 1 else Tt
            # after n cyclic shifts axes are back in order
            for li, (lam, ms, shapes, W, sel) in enumerate(info):
                sub = Tt[np.ix_(*sel, np.arange(len(cs)))]
                # per site index (k*m+i): reshape to (m,m) pairs
                shp = []
                for m in ms:
                    shp += [m, m]
                sub = sub.reshape(shp + [len(cs)])
                # G[P=(i..), Q=(k..)] = sub[(k1,i1),(k2,i2)...]
                perm = [2 * s + 1 for s in range(n)] + [2 * s for s in range(n)] + [2 * n]
                Gf = np.transpose(sub, perm).reshape(prod(ms), prod(ms), len(cs))
                Gr = np.einsum('pa,pqc,qb->abc', W, Gf, W, optimize=True)
                r = W.shape[1]
                iu = np.triu_indices(r)
                out[li][:, c0:c0 + len(cs)] = Gr[iu[0], iu[1], :]
            if verbose and (c0 // chunk) % max(1, (self.norb // chunk) // 20) == 0:
                print('    %s chunk %d/%d  %.0fs' % (b, c0, self.norb, time.time() - t0), flush=True)
        blocks = []
        for li, (lam, ms, shapes, W, sel) in enumerate(info):
            r = W.shape[1]
            blocks.append((b, lam, shapes, r, out[li]))
        if verbose:
            print('  block %s: %d blocks, max %d (%.1fs)' % (b, len(blocks), max(x[3] for x in blocks),
                                                          time.time() - t0), flush=True)
        return blocks

    def gram(self, x, blk):
        b, lam, shapes, r, rows = blk
        G = np.zeros((r, r)); iu = np.triu_indices(r)
        G[iu] = rows @ x; G = G + G.T - np.diag(np.diag(G))
        return G

    # ---------------- validation ----------------
    def moments_from_z(self, z):
        n = self.n
        reps = self.reps()
        x = np.zeros(self.norb)
        perms = list(itertools.permutations(range(n)))
        L = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'
        for o in range(self.norb):
            t = reps[o]
            lab, li = {}, 0
            for s in range(n):
                for (p, q) in MATCH[t[s]]:
                    lab[(s, p)] = L[li]; lab[(s, q)] = L[li]; li += 1
            subs = [''.join(lab[(s, p)] for s in range(n)) for p in range(8)]
            acc = 0
            for pm in perms:
                Z = np.transpose(z.reshape([3] * n), pm)
                ops = [Z] * 4 + [Z.conj()] * 4
                acc += np.real(np.einsum(','.join(subs) + '->', *ops, optimize='greedy'))
            x[o] = acc / len(perms)
        return x


def solve(R, obj, iso=True, keep=lambda bl: True, verbose=False, eps=1e-9, solver='clarabel'):
    import scipy.sparse as sp
    nx = R.norb
    Aeq = [np.eye(nx)[[R.norm]]]
    beq = [np.ones(1)]
    Aeq.append(R.Rel); beq.append(np.zeros(R.Rel.shape[0]))
    if iso:
        zi = np.where(R.zero)[0]
        Z = np.zeros((len(zi), nx)); Z[np.arange(len(zi)), zi] = 1
        Aeq.append(Z); beq.append(np.zeros(len(zi)))
    Aeq = np.vstack(Aeq); beq = np.concatenate(beq)
    rowsA, b, cones = [sp.csr_matrix(Aeq)], [beq], []
    import clarabel
    cones.append(clarabel.ZeroConeT(len(beq)))
    kept = []
    for bl in R.blocks:
        if not keep(bl):
            continue
        bname, lam, shapes, r, rows = bl
        iu = np.triu_indices(r)
        # clarabel svec: upper triangle column-major -> order by (col, row)
        order = np.lexsort((iu[0], iu[1]))
        scale = np.where(iu[0][order] == iu[1][order], 1.0, np.sqrt(2))
        rowsA.append(sp.csr_matrix(-(rows[order] * scale[:, None]))); b.append(np.zeros(len(order)))
        cones.append(clarabel.NonnegativeConeT(1) if r == 1 else clarabel.PSDTriangleConeT(r))
        kept.append(bl)
    A = sp.vstack(rowsA).tocsc()
    st = clarabel.DefaultSettings()
    st.verbose = verbose
    st.tol_gap_abs = eps; st.tol_gap_rel = eps; st.tol_feas = eps
    st.max_iter = 300
    s = clarabel.DefaultSolver(sp.csc_matrix((nx, nx)), obj, A, np.concatenate(b), cones, st)
    sol = s.solve()
    return sol, kept


if __name__ == '__main__':
    n = int(sys.argv[1])
    R = Relax4(n)
    if '--validate' in sys.argv:
        sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
        from lib import rand_z, isotropize, Q_def, SA_SB
        rng = np.random.default_rng(3)
        for iso in [True, False]:
            z = rand_z(n, rng); z = isotropize(z) if iso else z / np.linalg.norm(z)
            x = R.moments_from_z(z)
            SA, SB = SA_SB(z, n)
            print('validate iso=%s: norm-1 %.1e  rel %.1e  iso %.1e  objm-Qm %.1e objp-Qp %.1e  min eig %.1e' % (
                iso, x[R.norm] - 1, np.abs(R.Rel @ x).max(), np.abs(x[R.zero]).max(),
                R.objm @ x - (SA - SB) / 2, R.objp @ x - (SA + SB) / 2,
                min(np.linalg.eigvalsh(R.gram(x, bl)).min() for bl in R.blocks)), flush=True)
