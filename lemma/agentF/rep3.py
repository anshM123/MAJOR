"""Agent F: three-replica (degree-6) O(3)^n-twirled moment relaxation of the isotropic skew endpoint.

z in (C^3)^{(x)n}, |z| = 1, z^T z = 0.  Target: Q(z) = sum_K (-1/2)^{n-|K|} ||Im rho_K||^2 >= 0.

Moment variables: L(t) for t = (m_1, ..., m_n), m_s a perfect matching of the 6 slots
   a0 a1 a2 (three copies of z) and b0 b1 b2 (three copies of zbar),
t(z) = full contraction of z(x)z(x)z(x)zbar(x)zbar(x)zbar with delta's along m_s at site s.
Identified under S3(a) x S3(b) relabelling (same at all sites), conjugation a<->b (L real after
symmetrising z -> zbar, which leaves Q and isotropy invariant), and site permutations S_n.

Constraints (all valid for every isotropic unit z, after U(1)- and conj-averaging):
  * L(|z|^6) = 1;
  * isotropy: L(t) = 0 if some pair (a_i, a_j) (or (b_i, b_j)) is matched at every site;
  * PSD of the twirled Gram of psi3 = z(x)z(x)z  (charge-3 block),
  * PSD of the twirled Gram of psi21 = z(x)z(x)zbar (charge-1 block).
The per-site commutant of O(3) on (C^3)^{(x)3} is the Brauer algebra B_3(3) = C + M2 + M3 + C
(O(3) irreps j = 3, 2, 1 and the pseudoscalar 0, multiplicities 1, 2, 3, 1).  Its tensor powers give
PSD blocks indexed by lambda in {0,1,2,3}^n of size prod m_{lambda_s}; by S_n symmetry only sorted
lambda are needed.  Degree-4 (two-replica) constraints are implied (trace out replica 3).
"""
import numpy as np, itertools, sys, time
from math import prod

SLOTS = 6


def all_matchings(pts):
    if not pts:
        return [[]]
    a = pts[0]
    out = []
    for k in range(1, len(pts)):
        b = pts[k]
        rest = pts[1:k] + pts[k + 1:]
        for m in all_matchings(rest):
            out.append([(a, b)] + m)
    return out


MATCH = [tuple(sorted(tuple(sorted(p)) for p in m)) for m in all_matchings(list(range(6)))]
MIDX = {m: i for i, m in enumerate(MATCH)}
NM = len(MATCH)  # 15


def act(perm, mi):
    """image of matching index mi under point permutation perm (list)."""
    m = MATCH[mi]
    return MIDX[tuple(sorted(tuple(sorted((perm[a], perm[b]))) for a, b in m))]


# relabelling group on slots: S3 on a (0,1,2), S3 on b (3,4,5), conj swapping a_i <-> b_i
GROUP = []
for sa in itertools.permutations(range(3)):
    for sb in itertools.permutations(range(3)):
        base = list(sa) + [3 + x for x in sb]
        GROUP.append(base)
        GROUP.append([(x + 3) % 6 for x in base])  # then conj
GT = np.array([[act(g, mi) for mi in range(NM)] for g in GROUP])  # (72, 15)

ID = MIDX[((0, 3), (1, 4), (2, 5))]


def canon_codes(T):
    """T: (N, n) int array of matching indices.  Returns canonical integer code per row."""
    N, n = T.shape
    best = None
    w = 15 ** np.arange(n)[::-1]
    for g in range(GT.shape[0]):
        U = np.sort(GT[g][T], axis=1)
        code = U @ w
        best = code if best is None else np.minimum(best, code)
    return best


def iso_zero_mask(T):
    """rows where some same-type pair is matched at every site."""
    N, n = T.shape
    mask = np.zeros(N, bool)
    pairs = [(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5)]
    has = np.array([[p in MATCH[mi] for mi in range(NM)] for p in pairs])  # (6,15)
    for k in range(6):
        mask |= np.all(has[k][T], axis=1)
    return mask


# ---------------- per-site operators ----------------
def diagram_op(mi, posmap):
    """27x27 operator <i0 i1 i2| D |j0 j1 j2>; positions 0-2 = bra (top), 3-5 = ket (bottom).
    posmap: not used here; diagrams are matchings on positions."""
    m = MATCH[mi]
    D = np.zeros((27, 27))
    for idx in itertools.product(range(3), repeat=6):
        if all(idx[a] == idx[b] for a, b in m):
            i = idx[0] * 9 + idx[1] * 3 + idx[2]
            j = idx[3] * 9 + idx[4] * 3 + idx[5]
            D[i, j] += 1
    return D


DOPS = np.array([diagram_op(mi, None) for mi in range(NM)])  # (15,27,27)

# block slot maps: position -> slot
POSMAP = {
    'zzz': [3, 4, 5, 0, 1, 2],     # bra zbar zbar zbar ; ket z z z
    'zzzb': [3, 4, 2, 0, 1, 5],    # bra zbar zbar z    ; ket z z zbar
}
# diagram (matching on positions) -> matching on slots
DIAG2SLOT = {k: np.array([act(v, mi) for mi in range(NM)]) for k, v in POSMAP.items()}


def wedderburn(seed=1):
    """Real matrix units of the commutant span{D_m}.  Returns list of (j, m, E) with E[k][i] 27x27
    and coefficient arrays C[j] of shape (m, m, 15): E[k][i] = sum_d C[k,i,d] D_d."""
    rng = np.random.default_rng(seed)
    X = sum(rng.standard_normal() * (DOPS[d] + DOPS[d].T) for d in range(NM))
    w, V = np.linalg.eigh(X)
    # group eigenvalues
    groups = []
    i = 0
    while i < 27:
        j = i
        while j + 1 < 27 and abs(w[j + 1] - w[i]) < 1e-8:
            j += 1
        groups.append(V[:, i:j + 1])
        i = j + 1
    # spin via Casimir
    L = [np.zeros((3, 3)) for _ in range(3)]
    for k, (a, b) in enumerate([(1, 2), (2, 0), (0, 1)]):
        L[k][a, b] = 1; L[k][b, a] = -1
    I3 = np.eye(3)
    J = [np.kron(np.kron(l, I3), I3) + np.kron(np.kron(I3, l), I3) + np.kron(np.kron(I3, I3), l) for l in L]
    Cas = -sum(Jk @ Jk for Jk in J)
    projs = {}
    for G in groups:
        dim = G.shape[1]
        jj = int(round((dim - 1) / 2))
        c = np.trace(G.T @ Cas @ G) / dim
        assert abs(c - jj * (jj + 1)) < 1e-6, (dim, c)
        projs.setdefault(jj, []).append(G @ G.T)
    Y = sum(rng.standard_normal() * DOPS[d] for d in range(NM))
    Dflat = DOPS.reshape(NM, -1).T
    out = {}
    for jj, Ps in projs.items():
        m = len(Ps)
        E = [[None] * m for _ in range(m)]
        E[0][0] = Ps[0]
        for k in range(1, m):
            A = Ps[k] @ Y @ Ps[0]
            c = np.trace(A @ A.T) / np.trace(Ps[k])
            E[k][0] = A / np.sqrt(c)
            E[0][k] = E[k][0].T
        for k in range(m):
            for i in range(m):
                if E[k][i] is None:
                    E[k][i] = E[k][0] @ E[0][i]
        C = np.zeros((m, m, NM))
        for k in range(m):
            for i in range(m):
                coef, res, *_ = np.linalg.lstsq(Dflat, E[k][i].ravel(), rcond=None)
                assert np.linalg.norm(Dflat @ coef - E[k][i].ravel()) < 1e-9
                C[k, i] = coef
        out[jj] = (m, E, C)
    return out


WB = wedderburn()
JORDER = [3, 2, 1, 0]
MULT = {j: WB[j][0] for j in WB}


# ---- global replica symmetry of psi (automatically respected by the orbit identification) ----
def _perm_op(perm):
    """operator on V^{(x)3} permuting tensor factors: e_{i0 i1 i2} -> e_{i_perm...}"""
    P = np.zeros((27, 27))
    for idx in itertools.product(range(3), repeat=3):
        new = tuple(idx[perm[r]] for r in range(3))
        P[new[0] * 9 + new[1] * 3 + new[2], idx[0] * 9 + idx[1] * 3 + idx[2]] = 1
    return P


def _mult_rep(P):
    out = {}
    for j in WB:
        m, E, C = WB[j]
        out[j] = np.array([[np.trace(E[i][k] @ P) / (2 * j + 1) for i in range(m)] for k in range(m)])
    return out


SYMGROUP = {
    'zzzb': [_mult_rep(_perm_op(p)) for p in [(0, 1, 2), (1, 0, 2)]],
    'zzz': [_mult_rep(_perm_op(p)) for p in itertools.permutations(range(3))],
}


def sym_basis(b, lam):
    Pj = None
    for rep in SYMGROUP[b]:
        M = np.ones((1, 1))
        for j in lam:
            M = np.kron(M, rep[j])
        Pj = M if Pj is None else Pj + M
    Pj /= len(SYMGROUP[b])
    Pj = 0.5 * (Pj + Pj.T)
    w, V = np.linalg.eigh(Pj)
    return V[:, w > 0.5]


# ---------------- build relaxation ----------------
class Relax:
    def __init__(self, n, verbose=True, reduce=True):
        self.n = n
        self.reduce = reduce
        t0 = time.time()
        T = np.array(list(itertools.product(range(NM), repeat=n)), dtype=np.int64)  # diagram tuples (slot-matching indices)
        codes = canon_codes(T)
        uniq, inv = np.unique(codes, return_inverse=True)
        self.norb = len(uniq)
        self.orb_of_slot_tuple = inv  # index: tuple of slot-matchings in lexicographic order
        zero = iso_zero_mask(T)
        zorb = np.zeros(self.norb, bool)
        zorb[inv[zero]] = True
        self.zero_orbits = np.where(zorb)[0]
        self.T = T
        w = 15 ** np.arange(n)[::-1]
        self.w = w
        if verbose:
            print('n=%d: %d orbits (%d isotropy-zero), %.1fs' % (n, self.norb, zorb.sum(), time.time() - t0))
        # per block: orbit index of each diagram tuple
        self.blk_orb = {}
        for b, mp in DIAG2SLOT.items():
            slotT = mp[T]
            self.blk_orb[b] = inv[slotT @ w]
        # normalisation & objective
        self.norm_orb = self.orbit_of([ID] * n)
        self.obj = np.zeros(self.norb)
        A_in = MIDX[((0, 4), (1, 3), (2, 5))]
        B_in = MIDX[((0, 1), (2, 5), (3, 4))]
        for r in range(n + 1):
            for K in itertools.combinations(range(n), r):
                cf = (-0.5) ** (n - r) / 2
                tA = [A_in if s in K else ID for s in range(n)]
                tB = [B_in if s in K else ID for s in range(n)]
                self.obj[self.orbit_of(tA)] += cf
                self.obj[self.orbit_of(tB)] -= cf
        self.build_blocks(verbose)

    def orbit_of(self, slot_tuple):
        return self.orb_of_slot_tuple[np.array(slot_tuple) @ self.w]

    def build_blocks(self, verbose):
        """Change of basis diagrams -> matrix units, site by site (mode products), then extract sorted-lambda
        blocks.  Rows of CM: (j, k, i) for E^j_{k i}."""
        n = self.n
        self.blocks = []
        t0 = time.time()
        rowid = {}
        CM = []
        for j in JORDER:
            m = MULT[j]
            for k in range(m):
                for i in range(m):
                    rowid[(j, k, i)] = len(CM); CM.append(WB[j][2][k, i])
        CM = np.array(CM)  # (15,15)
        lam_info = []
        for lam in itertools.combinations_with_replacement(JORDER, n):
            ms = [MULT[j] for j in lam]
            size = prod(ms)
            idxs = list(itertools.product(*[range(m) for m in ms]))
            pairs, sel = [], []
            for a in range(size):
                for c in range(a, size):
                    i, k = idxs[a], idxs[c]
                    sel.append(tuple(rowid[(lam[s], k[s], i[s])] for s in range(n)))
                    pairs.append((a, c))
            lam_info.append((lam, size, pairs, tuple(np.array(sel).T)))
        chunk = max(1, int(2e7 // (15 ** n)))
        for b in DIAG2SLOT:
            orb = self.blk_orb[b]
            out = [np.zeros((len(pairs), self.norb)) for (lam, size, pairs, sel) in lam_info]
            for c0 in range(0, self.norb, chunk):
                cols = np.arange(c0, min(self.norb, c0 + chunk))
                msk = (orb >= c0) & (orb < c0 + len(cols))
                Tt = np.zeros((15 ** n, len(cols)))
                Tt[np.where(msk)[0], orb[msk] - c0] = 1.0
                Tt = Tt.reshape([15] * n + [len(cols)])
                for s in range(n):
                    Tt = np.tensordot(CM, Tt, axes=([1], [s]))
                    Tt = np.moveaxis(Tt, 0, s)
                for li, (lam, size, pairs, sel) in enumerate(lam_info):
                    out[li][:, cols] = Tt[sel]
                del Tt
            for li, (lam, size, pairs, sel) in enumerate(lam_info):
                rows = out[li]
                if self.reduce:
                    V = sym_basis(b, lam)
                    r = V.shape[1]
                    if r == 0:
                        continue
                    Gc = np.zeros((size, size, self.norb))
                    ia = np.array([p[0] for p in pairs]); ic = np.array([p[1] for p in pairs])
                    Gc[ia, ic] = rows; Gc[ic, ia] = rows
                    Gr = np.einsum('ai,abo,bk->iko', V, Gc, V, optimize=True)
                    pr = [(a, c) for a in range(r) for c in range(a, r)]
                    rows = np.array([Gr[a, c] for (a, c) in pr])
                    self.blocks.append((b, lam, r, pr, rows))
                else:
                    self.blocks.append((b, lam, size, pairs, rows))
        if verbose:
            print('  built %d PSD blocks (max size %d) in %.1fs' % (len(self.blocks),
                  max(bl[2] for bl in self.blocks), time.time() - t0))

    def moments_from_z(self, z):
        """S_n-averaged true moment vector of z (for validation)."""
        n = self.n
        acc = 0
        perms = list(itertools.permutations(range(n)))
        for p in perms:
            acc = acc + self._moments(np.transpose(z.reshape([3] * n), p))
        return acc / len(perms)

    def _moments(self, Z):
        n = self.n
        reps = {}
        for idx in range(self.T.shape[0]):
            o = self.orb_of_slot_tuple[idx]
            if o not in reps:
                reps[o] = self.T[idx]
        x = np.zeros(self.norb)
        letters = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'
        for o, t in reps.items():
            # assign index letters: slot (s, p) -> letter
            lab = {}
            li = 0
            for s in range(n):
                for (p, q) in MATCH[t[s]]:
                    lab[(s, p)] = letters[li]; lab[(s, q)] = letters[li]; li += 1
            subs = [''.join(lab[(s, p)] for s in range(n)) for p in range(6)]
            ops = [Z, Z, Z, Z.conj(), Z.conj(), Z.conj()]
            x[o] = np.real(np.einsum(','.join(subs) + '->', *ops, optimize='greedy'))
        return x

    def gram(self, x, blk):
        b, lam, size, pairs, rows = blk
        vals = rows @ x
        G = np.zeros((size, size))
        for (a, c), v in zip(pairs, vals):
            G[a, c] = G[c, a] = v
        return G


def solve(R, extra=None, solver='CLARABEL', verbose=False):
    import cvxpy as cp
    x = cp.Variable(R.norb)
    cons = [x[R.norm_orb] == 1]
    if len(R.zero_orbits):
        cons.append(x[R.zero_orbits] == 0)
    for (b, lam, size, pairs, rows) in R.blocks:
        vals = rows @ x
        if size == 1:
            cons.append(vals >= 0)
            continue
        # assemble symmetric matrix
        import scipy.sparse as sp
        ri = [a * size + c for (a, c) in pairs] + [c * size + a for (a, c) in pairs]
        ci = list(range(len(pairs))) * 2
        S = sp.csr_matrix((np.ones(len(ri)), (ri, ci)), shape=(size * size, len(pairs)))
        S.data[:] = 1.0  # diagonal entries counted once
        S.sum_duplicates(); S.data[:] = 1.0
        M = cp.reshape(S @ vals, (size, size), order='C')
        cons.append(0.5 * (M + M.T) >> 0)
    if extra is not None:
        cons += extra(x)
    prob = cp.Problem(cp.Minimize(R.obj @ x), cons)
    prob.solve(solver=solver, verbose=verbose)
    return prob, x, cons


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    R = Relax(n)
    # validation on random isotropic z
    sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
    from lib import rand_z, isotropize, Q_def
    rng = np.random.default_rng(0)
    for trial in range(2 if n <= 4 else 0):
        z = isotropize(rand_z(n, rng))
        x = R.moments_from_z(z)
        mins = min(np.linalg.eigvalsh(R.gram(x, bl)).min() for bl in R.blocks)
        print('  validate: norm %.3e  iso %.2e  obj-Q %.2e  min block eig %.2e' % (
            x[R.norm_orb] - 1, np.abs(x[R.zero_orbits]).max() if len(R.zero_orbits) else 0,
            R.obj @ x - Q_def(z, n), mins))
    prob, xv, _ = solve(R, verbose=('-v' in sys.argv))
    print('n=%d three-replica SDP min of Q: %s  (%s)' % (n, prob.value, prob.status))
    np.save('rep3_x_n%d.npy' % n, xv.value)
