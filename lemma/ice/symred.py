"""Site-symmetry (S_k) reduced replica relaxation for q_k(t, C) >= 0, rank C <= 2 (Jobs A and B).

Coordinates (same as agentO): every moment family X_f (letter string f = a^p b^q on r replicas) lies in
(x)_l A_l(r), A_l = commutant of U(n_l) on (C^{n_l})^{(x) r}, with block decomposition A_l = (+)_mu M_{m_mu}
(highest-weight bases, rep.Factor).  A block of X_f is labelled lam = (lam_0..lam_{k-1}; lam_Q).

Reductions, all exact:
  * G_f = S_p x S_q (left and right):  X_lam = B_lam Y_lam B_lam^T      (agentO, admm.Family)
  * transpose:                         Y_lam symmetric
  * site permutations S_k (NEW):       X_{s.lam} = Pi_s X_lam Pi_s^T, so only one block per S_k-orbit of lam is
                                       kept, and Y_lam commutes with R_s = B^T Pi_s B for s in Stab(lam);
                                       variables = orthonormal basis of {Y sym : R_s Y R_s^T = Y}.
PSD blocks of every Gram class (F, rows):  M(X) restricted to a codomain block nu (one per S_k-orbit) commutes
with  Stab(nu) (site permutations, Pi_s)  x  replica permutations pi with pi(F) = F that map the row set into itself
(P_pi (x) (x)_l H^T V_pi H).  It is block-diagonalised numerically into isotypic pieces M_rho (one copy per irrep);
M >= 0  <=>  all M_rho >= 0.  Equalities: images on orbit representatives of the target blocks, row-reduced.

Everything is real.  Linear maps are Kronecker products of per-factor maps (HS-orthonormal coordinates), applied
blockwise.
"""
import itertools, time, sys, os, math
import numpy as np
import scipy.sparse as sp
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'lib'))
import rep  # noqa: E402


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ small helpers
def perm_to(f, alpha):
    """p with V_p|f> = |alpha>, i.e. alpha[p[j]] = f[j]  (agentO convention)."""
    p = [None] * len(f); used = set()
    for j, c in enumerate(f):
        for i, ca in enumerate(alpha):
            if i not in used and ca == c:
                p[j] = i; used.add(i); break
    return tuple(p)


def famname(s):
    return 'a' * s.count('a') + 'b' * s.count('b')


def charge(x, F):
    return sum(1 for s, c in enumerate(x) if c == 'a' and s not in F) - \
        sum(1 for s, c in enumerate(x) if c == 'a' and s in F)


def strings(r, prefix=''):
    return [prefix + ''.join(s) for s in itertools.product('ab', repeat=r - len(prefix))]


def all_classes(r, Fs, prefix=''):
    out = []
    for F in Fs:
        bys = {}
        for x in strings(r, prefix):
            bys.setdefault(charge(x, F), []).append(x)
        for s, rows in sorted(bys.items()):
            out.append((tuple(F), rows))
    return out


def young(p, q):
    return [s + tuple(p + x for x in t) for s in itertools.permutations(range(p))
            for t in itertools.permutations(range(q))]


def svec_index(m):
    """Clarabel PSDTriangle ordering: upper triangle, column-wise (i <= j), off-diagonal scaled by sqrt 2."""
    I, J = [], []
    for j in range(m):
        for i in range(j + 1):
            I.append(i); J.append(j)
    I = np.array(I); J = np.array(J)
    w = np.where(I == J, 1.0, np.sqrt(2.0))
    return I, J, w


class FullFactor:
    """All operators on (C^n)^{(x) r} (no twirl), matrix-unit basis; used for the site that carries the fixed
    vectors x, y of the EP_3 slice constraint."""
    def __init__(self, n, r):
        self.n, self.r = n, r
        self.N = n ** r
        self.m = [self.N]
        self.dimB = self.N ** 2
        self.offsets = np.array([0, self.dimB])
        self.blocks = [(None, 1, np.eye(self.N))]
        self.F = ()

    def coords(self, X):
        return np.asarray(X).reshape(-1)

    def blockslices(self):
        return [(0, self.N)]


class ScalarFactor:
    """1-dimensional target (for functionals)."""
    m = [1]; dimB = 1; offsets = np.array([0, 1]); F = ()

    def blockslices(self):
        return [(0, 1)]


def hs_to_op(T, ms):
    """(..., m0^2, m1^2, ...) HS block tensor -> (..., P, P) operator (row index (i0..), col (j0..))."""
    L = len(ms); lead = T.shape[:T.ndim - L]; nl = len(lead)
    T = T.reshape(lead + tuple(x for m in ms for x in (m, m)))
    ax = list(range(nl)) + [nl + 2 * l for l in range(L)] + [nl + 2 * l + 1 for l in range(L)]
    P = int(np.prod(ms))
    return T.transpose(ax).reshape(lead + (P, P))


def op_to_hs(X, ms):
    L = len(ms); lead = X.shape[:X.ndim - 2]; nl = len(lead)
    X = X.reshape(lead + tuple(ms) + tuple(ms))
    ax = list(range(nl))
    for l in range(L):
        ax += [nl + l, nl + L + l]
    return X.transpose(ax).reshape(lead + tuple(m * m for m in ms))


def kron_modes(mats, T, lead=1):
    """Apply mats[l] (out x in) on axis lead+l of T."""
    for l, M in enumerate(mats):
        T = np.moveaxis(np.tensordot(M, T, axes=([1], [lead + l])), 0, lead + l)
    return T


# ------------------------------------------------------------------ problem data
class Problem:
    """ns = (n_site,)*k + (2,);  r replicas.  Per-factor algebras and maps."""
    def __init__(self, ns, r=4, t=0.5):
        self.ns = tuple(ns); self.L = len(ns); self.k = self.L - 1; self.r = r; self.t = t
        for l in range(self.k):
            assert ns[l] == ns[0], 'all sites must have equal dimension (site symmetry)'
        self.fac = [rep.factor(n, r, ()) for n in ns]
        self.blk = [f.blockslices() for f in self.fac]
        self.site_perms = list(itertools.permutations(range(self.k)))
        self._mapcache = {}

    # per-factor generic map with caching
    def fmap(self, key, l, fin, fout, fn):
        kk = (key, self.ns[l], id(fin), id(fout))
        if kk not in self._mapcache:
            M = rep.map_matrix(fin, fout, fn)
            M[np.abs(M) < 1e-12] = 0.0
            self._mapcache[kk] = M
        return self._mapcache[kk]

    def gram_entry_mats(self, F, alpha, beta, fam):
        r = self.r
        p = perm_to(fam, alpha); q = perm_to(fam, beta)
        mats = []
        for l, n in enumerate(self.ns):
            fin = self.fac[l]; fout = rep.factor(n, r, F)
            Vp = rep.perm_op(n, p); Vq = rep.perm_op(n, q)
            fn = (lambda Vp, Vq, n: (lambda X: rep.partial_transpose(Vp @ X @ Vq.T, n, r, F)))(Vp, Vq, n)
            mats.append(self.fmap(('gram', F, p, q), l, fin, fout, fn))
        return mats

    def functional_vec(self, ops):
        """per-factor HS coordinate vectors of the operators ops[l] (functional X -> Tr(op X))."""
        return [self.fac[l].coords(ops[l]) for l in range(self.L)]

    def objective_ops(self, t=None, pair=(0, None)):
        """Z_t = F_Q prod_i (I - t F_i) on replicas (i0, i1) (default (0, r-1))."""
        t = self.t if t is None else t
        r = self.r
        i0, i1 = pair[0], (r - 1 if pair[1] is None else pair[1])
        sw = list(range(r)); sw[i0], sw[i1] = i1, i0
        ops = []
        for l, n in enumerate(self.ns):
            V = rep.perm_op(n, tuple(sw)); I = np.eye(n ** r)
            ops.append((I - t * V) if l < self.L - 1 else V)
        return ops


# ------------------------------------------------------------------ family variables
class FamVars:
    """Site- and G_f-reduced variables for one family."""
    def __init__(self, P, fam, verbose=False):
        self.P = P; self.fam = fam
        L, k, r = P.L, P.k, P.r
        pa = fam.count('a')
        grp = young(pa, r - pa)
        rho = []
        for l in range(L):
            f = P.fac[l]; n = P.ns[l]
            rho.append([[H.T @ rep.perm_op(n, g) @ H for (_, _, H) in f.blocks] for g in grp])
        nb = [len(b) for b in P.blk]
        # site orbits of block labels: canonical rep = sorted site part
        reps = sorted(set(tuple(sorted(lam[:k])) + (lam[k],) for lam in itertools.product(*[range(x) for x in nb])))
        self.orbits = []
        nvar = 0
        for lam in reps:
            ms = [P.blk[l][lam[l]][1] for l in range(L)]
            Pd = int(np.prod(ms))
            Pm = np.zeros((Pd, Pd))
            for gi in range(len(grp)):
                K = np.ones((1, 1))
                for l in range(L):
                    K = np.kron(K, rho[l][gi][lam[l]])
                Pm += K
            Pm /= len(grp); Pm = 0.5 * (Pm + Pm.T)
            ev, U = np.linalg.eigh(Pm)
            B = U[:, ev > 0.5]
            m = B.shape[1]
            if m == 0:
                continue
            stab = [s for s in P.site_perms if all(lam[s[j]] == lam[j] for j in range(k))]
            members = {}
            for s in P.site_perms:
                lp = tuple(lam[s[j]] for j in range(k)) + (lam[k],)
                if lp not in members:
                    members[lp] = s
            # invariant symmetric matrices under R_s
            Rs = []
            for s in stab:
                Pi = np.eye(Pd).reshape(ms + [Pd])
                Pi = Pi.transpose(list(s) + [k, L]).reshape(Pd, Pd)  # Pi v = v.reshape(ms).transpose(s+[k])
                Rs.append(B.T @ Pi @ B)
            Y = self._sym_inv_basis(Rs, m)
            if Y.shape[0] == 0:
                continue
            self.orbits.append(dict(lam=lam, ms=ms, B=B, m=m, stab=stab, members=members, Y=Y,
                                    off=nvar, nv=Y.shape[0]))
            nvar += Y.shape[0]
        self.nvar = nvar
        if verbose:
            log(f'  family {fam}: {len(self.orbits)} orbits, {nvar} variables, max block m '
                f'{max(o["m"] for o in self.orbits)}')

    @staticmethod
    def _sym_inv_basis(Rs, m):
        """Orthonormal (Frobenius) basis of symmetric m x m matrices Y with R Y R^T = Y for all R in Rs."""
        if len(Rs) <= 1:
            I, J = np.triu_indices(m)
            Y = np.zeros((len(I), m, m))
            for a, (i, j) in enumerate(zip(I, J)):
                if i == j:
                    Y[a, i, i] = 1.0
                else:
                    Y[a, i, j] = Y[a, j, i] = 1 / np.sqrt(2)
            return Y
        # projector on vec(Y): avg R(x)R, then symmetrise
        Pm = np.zeros((m * m, m * m))
        for R in Rs:
            Pm += np.kron(R, R)
        Pm /= len(Rs)
        Sw = np.eye(m * m).reshape(m, m, m, m).transpose(1, 0, 2, 3).reshape(m * m, m * m)
        Pm = Pm @ (0.5 * (np.eye(m * m) + Sw))
        Pm = 0.5 * (Pm + Pm.T)
        ev, U = np.linalg.eigh(Pm)
        U = U[:, ev > 0.5]
        Y = U.T.reshape(-1, m, m)
        return 0.5 * (Y + Y.transpose(0, 2, 1))

    def hs_rep(self, o):
        """HS tensor of the representative block for all variables of orbit o: (nv, m0^2, ..., m_{L-1}^2)."""
        X = np.einsum('pa,vab,qb->vpq', o['B'], o['Y'], o['B'], optimize=True)
        return op_to_hs(X, o['ms'])

    def hs_member(self, o, hsr, s):
        """HS tensor of the member block s.lam:  axis j <- axis s[j]."""
        k = self.P.k
        return hsr.transpose([0] + [1 + x for x in s] + [1 + k])

    # --- extraction of reduced coordinates from a full HS tensor (validation)
    def extract(self, T):
        P = self.P
        y = np.zeros(self.nvar)
        for o in self.orbits:
            sl = tuple(slice(P.blk[l][o['lam'][l]][0], P.blk[l][o['lam'][l]][0] + o['ms'][l] ** 2)
                       for l in range(P.L))
            X = hs_to_op(T[sl], o['ms'])
            Yl = o['B'].T @ X @ o['B']
            y[o['off']:o['off'] + o['nv']] = np.einsum('vab,ab->v', o['Y'], Yl)
        return y

    def embed(self, y):
        P = self.P
        T = np.zeros(tuple(f.dimB for f in P.fac))
        for o in self.orbits:
            hsr = np.einsum('v,v...->...', y[o['off']:o['off'] + o['nv']], self.hs_rep(o))[None]
            for lp, s in o['members'].items():
                sl = tuple(slice(P.blk[l][lp[l]][0], P.blk[l][lp[l]][0] + P.blk[l][lp[l]][1] ** 2)
                           for l in range(P.L))
                T[sl] = self.hs_member(o, hsr, s)[0]
        return T


# ------------------------------------------------------------------ applying Kronecker maps blockwise
def target_reps(tgt_blk, k, site_sym=True, keep=None):
    """Orbit representatives (sorted site part) of target block labels; keep(nu) filters."""
    nb = [len(b) for b in tgt_blk]
    out = set()
    for nu in itertools.product(*[range(x) for x in nb]):
        if site_sym:
            nu = tuple(sorted(nu[:k])) + tuple(nu[k:])
        if keep is None or keep(nu):
            out.add(nu)
    return sorted(out)


def apply_to_target(P, FV, mats, tgt_blk, nu, cache=None):
    """Images of all variables of family FV in target block nu:  list of (orbit, array (nv, prod m_nu^2))."""
    L = P.L
    msn = [tgt_blk[l][nu[l]][1] for l in range(L)]
    out = []
    for o in FV.orbits:
        hsr = None
        acc = None
        for lp, s in o['members'].items():
            sub = []
            ok = True
            for l in range(L):
                ot, mt = tgt_blk[l][nu[l]]
                os_, ms_ = P.blk[l][lp[l]]
                M = mats[l][ot:ot + mt * mt, os_:os_ + ms_ * ms_]
                if np.abs(M).max() < 1e-12:
                    ok = False; break
                sub.append(M)
            if not ok:
                continue
            if hsr is None:
                hsr = FV.hs_rep(o) if cache is None else cache.get(FV, o)
            T = kron_modes(sub, FV.hs_member(o, hsr, s))
            acc = T if acc is None else acc + T
        if acc is not None:
            out.append((o, acc.reshape(acc.shape[0], -1)))
    return out


class HSCache:
    def __init__(self, maxitems=4000):
        self.d = {}; self.maxitems = maxitems

    def get(self, FV, o):
        key = (FV.fam, o['off'])
        if key not in self.d:
            if len(self.d) > self.maxitems:
                self.d.clear()
            self.d[key] = FV.hs_rep(o)
        return self.d[key]


# ------------------------------------------------------------------ symmetry decomposition of a PSD block
def decompose(n, elems, apply, sub_avgs, rng, tol=1e-7, tries=4):
    """Isotypic decomposition of a real orthogonal representation on R^n.
    elems: list of group elements; apply(g, M) -> rho(g) @ M; sub_avgs: list of lists of elements whose sequential
    averages give the Reynolds operator (commuting subgroups whose product is the group).
    Returns list of V_rho (n x m_rho): one copy per irrep, so that for every M in the commutant, M >= 0 iff all
    V_rho^T M V_rho >= 0."""
    if len(elems) <= 1:
        return [np.eye(n)]

    def reynolds(A):
        for grp in sub_avgs:
            if len(grp) <= 1:
                continue
            S = np.zeros_like(A)
            for g in grp:
                S += apply(g, apply(g, A).T).T  # g A g^T
            A = S / len(grp)
        return A

    G = len(elems)
    for attempt in range(tries):
        A = rng.standard_normal((n, n)); A = A + A.T
        Z = reynolds(A); Z = 0.5 * (Z + Z.T)
        ev, U = np.linalg.eigh(Z)
        scale = max(1.0, np.abs(ev).max())
        cl = [[0]]
        for i in range(1, n):
            if ev[i] - ev[cl[-1][-1]] < tol * scale:
                cl[-1].append(i)
            else:
                cl.append([i])
        # characters of every cluster
        chi = np.zeros((len(cl), G))
        for gi, g in enumerate(elems):
            GU = apply(g, U)
            d = np.einsum('ij,ij->j', U, GU)
            for ci, c in enumerate(cl):
                chi[ci, gi] = d[c].sum()
        norms = (chi ** 2).sum(1) / G
        if np.abs(norms - 1).max() > 1e-5:
            continue  # accidental degeneracy, retry
        # group clusters by character
        groups = []
        for ci in range(len(cl)):
            for gr in groups:
                if np.abs(chi[gr[0]] - chi[ci]).max() < 1e-5:
                    gr.append(ci); break
            else:
                groups.append([ci])
        A2 = rng.standard_normal((n, n))
        Z2 = reynolds(A2)
        Vs = []
        ok = True
        for gr in groups:
            U1 = U[:, cl[gr[0]]]
            v1 = U1[:, 0]
            cols = [v1]
            w = Z2 @ v1
            for ci in gr[1:]:
                Uj = U[:, cl[ci]]
                vj = Uj @ (Uj.T @ w)
                nrm = np.linalg.norm(vj)
                if nrm < 1e-8:
                    ok = False; break
                cols.append(vj / nrm)
            if not ok:
                break
            Vs.append(np.stack(cols, 1))
        if not ok:
            continue
        tot = sum(V.shape[1] * len(cl[gr[0]]) for V, gr in zip(Vs, groups))
        assert tot == n, (tot, n)
        return Vs
    raise RuntimeError('symmetry decomposition failed')


# ------------------------------------------------------------------ the relaxation
class SDP:
    """Collects variables, equalities, PSD pieces, objective for one relaxation variant."""
    def __init__(self, P, fams, verbose=True, seed=0):
        self.P = P; self.verbose = verbose
        t0 = time.time()
        self.FV = {f: FamVars(P, f, verbose) for f in fams}
        self.fams = list(fams)
        self.off = {}
        o = 0
        for f in fams:
            self.off[f] = o; o += self.FV[f].nvar
        self.nvar = o
        self.cache = HSCache()
        self.eq_rows = []      # list of (rows array (nr, nvar) dense-sparse csr)
        self.psd = []          # list of dict(m, A (t x nvar) csr, label)
        self.rng = np.random.default_rng(seed)
        self.c = None
        self.tau = None
        if verbose:
            log(f'variables: {self.nvar} ({", ".join(f"{f}:{self.FV[f].nvar}" for f in fams)}); '
                f'{time.time()-t0:.1f}s')

    # ---------- functionals
    def functional(self, fam, vecs):
        """Row vector (nvar) of X -> <(x)_l vecs[l], X_fam>."""
        P = self.P
        mats = [v[None, :] for v in vecs]
        tgt = [[(0, 1)] for _ in range(P.L)]
        row = np.zeros(self.nvar)
        for o, img in apply_to_target(P, self.FV[fam], mats, tgt, (0,) * P.L, self.cache):
            row[self.off[fam] + o['off']: self.off[fam] + o['off'] + o['nv']] = img[:, 0]
        return row

    def set_objective(self, t=None):
        P = self.P
        fam = 'a' * (P.r - 1) + 'b'
        self.c = self.functional(fam, P.functional_vec(P.objective_ops(t)))
        ids = [np.eye(n ** P.r) for n in P.ns]
        self.tau = self.functional(fam, P.functional_vec(ids))

    # ---------- equalities
    def add_equalities(self):
        """Marginals Tr_s X_f = Tr_s' X_f' and Stiefel contrasts at an a-replica (agentO relax.py), on orbit
        representatives of target blocks, row-reduced per block."""
        P = self.P; r = P.r; L = P.L
        fac3 = [rep.factor(n, r - 1, ()) for n in P.ns]
        ptr = {}
        for l, n in enumerate(P.ns):
            for s in range(r):
                ptr[(l, s)] = P.fmap(('ptr', s), l, P.fac[l], fac3[l], rep.ptrace(n, r, s))
        lq = L - 1
        stiefQ = {}
        for s in range(r):
            ins = rep.map_matrix(fac3[lq], P.fac[lq], rep.insert_identity(2, r, s))
            stiefQ[s] = np.eye(P.fac[lq].dimB) - 0.5 * ins @ ptr[(lq, s)]
        groups = {}
        stief = []
        for fam in self.fams:
            seen = set()
            for s in range(r):
                if fam[s] in seen:
                    continue
                seen.add(fam[s])
                g = fam[:s] + fam[s + 1:]
                groups.setdefault(g, []).append((fam, [ptr[(l, s)] for l in range(L)]))
            if 'a' in fam:
                s = fam.index('a')
                stief.append((fam, [ptr[(l, s)] for l in range(L - 1)] + [stiefQ[s]]))
        eqs = []
        for g, lst in groups.items():
            for (f1, m1) in lst[1:]:
                eqs.append(([(lst[0][0], lst[0][1], 1.0), (f1, m1, -1.0)],
                            [f.blockslices() for f in fac3]))
        for fam, mats in stief:
            tb = [f.blockslices() for f in fac3[:-1]] + [P.fac[lq].blockslices()]
            eqs.append(([(fam, mats, 1.0)], tb))
        nrows = 0
        t0 = time.time()
        for terms, tb in eqs:
            for nu in target_reps(tb, P.k):
                blocks = {}
                for fam, mats, cf in terms:
                    for o, img in apply_to_target(P, self.FV[fam], mats, tb, nu, self.cache):
                        blocks[(fam, o['off'])] = (self.off[fam] + o['off'], cf * img)
                if not blocks:
                    continue
                nr = next(iter(blocks.values()))[1].shape[1]
                cols = sorted(blocks.values(), key=lambda z: z[0])
                Mloc = np.hstack([c[1].T for c in cols])  # (nr, nloc)
                idx = np.concatenate([np.arange(c[0], c[0] + c[1].shape[0]) for c in cols])
                if np.abs(Mloc).max() < 1e-12:
                    continue
                # row-reduce
                U, sv, Vt = np.linalg.svd(Mloc, full_matrices=False)
                rk = int((sv > 1e-10 * sv[0]).sum())
                R = sv[:rk, None] * Vt[:rk]
                R = sp.csr_matrix((R.ravel(), (np.repeat(np.arange(rk), len(idx)), np.tile(idx, rk))),
                                  shape=(rk, self.nvar))
                self.eq_rows.append(R)
                nrows += rk
        if self.verbose:
            log(f'equalities: {nrows} rows after per-block reduction ({time.time()-t0:.1f}s)')

    # ---------- Gram classes
    def class_entries(self, F, rows):
        r = self.P.r
        ents = []
        for i, x in enumerate(rows):
            for j, y in enumerate(rows):
                if j < i:
                    continue
                alpha = ''.join(y[s] if s in F else x[s] for s in range(r))
                beta = ''.join(x[s] if s in F else y[s] for s in range(r))
                fam = famname(alpha)
                ents.append((i, j, fam, alpha, beta))
        return ents

    def replica_group(self, F, rows):
        r = self.P.r
        out = []
        for pi in itertools.permutations(range(r)):
            if set(pi[s] for s in F) != set(F):
                continue
            perm = []
            for x in rows:
                xn = [None] * r
                for j in range(r):
                    xn[pi[j]] = x[j]
                xn = ''.join(xn)
                if xn not in rows:
                    perm = None; break
                perm.append(rows.index(xn))
            if perm is not None:
                out.append((pi, tuple(perm)))
        return out

    def add_class(self, F, rows, label=None, post=None, site_sym=True, use_rep_sym=True):
        """Gram class (F, rows).  post: optional per-factor post-maps (list of (fout, fn)) applied after the
        Gram rearrangement, used for localizing constraints (Job B); then site_sym/use_rep_sym are switched off
        unless the post-maps are symmetric."""
        P = self.P; r = P.r; L = P.L; k = P.k
        F = tuple(sorted(F))
        ents = [e for e in self.class_entries(F, rows)]
        missing = [e[2] for e in ents if e[2] not in self.FV]
        if missing:
            raise ValueError(f'class {F} {rows} needs families {set(missing)}')
        if post is None:
            facF = [rep.factor(n, r, F) for n in P.ns]
            emats = [P.gram_entry_mats(F, a, b, fam) for (_, _, fam, a, b) in ents]
        else:
            facF = [po[0] for po in post]
            emats = []
            for (_, _, fam, a, b) in ents:
                base = P.gram_entry_mats(F, a, b, fam)
                emats.append([po[1] @ M for po, M in zip(post, base)])
        tblk = [f.blockslices() for f in facF]
        R = len(rows)
        rgrp = self.replica_group(F, rows) if (use_rep_sym and post is None) else [(tuple(range(r)), tuple(range(R)))]
        t0 = time.time()
        npieces = 0; maxm = 0; tsum = 0
        for nu in target_reps(tblk, k, site_sym=site_sym):
            msn = [tblk[l][nu[l]][1] for l in range(L)]
            Pn = int(np.prod(msn))
            n = R * Pn
            # images per entry
            imgs = []
            any_nz = False
            for e, (i, j, fam, a, b) in enumerate(ents):
                lst = apply_to_target(P, self.FV[fam], emats[e], tblk, nu, self.cache)
                lst = [(o, hs_to_op(img.reshape((-1,) + tuple(m * m for m in msn)), msn)) for o, img in lst]
                lst = [(o, S) for o, S in lst if np.abs(S).max() > 1e-13]
                any_nz |= bool(lst)
                imgs.append(lst)
            if not any_nz:
                continue
            # symmetry group of the block
            if site_sym:
                stab = [s for s in P.site_perms if all(nu[s[j]] == nu[j] for j in range(k))]
            else:
                stab = [tuple(range(k))]
            Rrep = []
            for pi, perm in rgrp:
                mats_pi = []
                for l, nl in enumerate(P.ns):
                    H = facF[l].blocks[nu[l]][2]
                    mats_pi.append(H.T @ rep.perm_op(nl, pi) @ H)
                Rrep.append((perm, mats_pi))
            elems = [(s, rr) for s in range(len(stab)) for rr in range(len(Rrep))]
            shp = [R] + msn

            def apply(g, M, stab=stab, Rrep=Rrep, shp=shp):
                s, rr = g
                c = M.shape[1]
                T = M.reshape(shp + [c])
                perm, mats_pi = Rrep[rr]
                T = kron_modes(mats_pi, T, lead=1)
                Tn = np.empty_like(T)
                Tn[list(perm)] = T  # row x -> perm[x]
                T = Tn
                sg = stab[s]
                T = T.transpose([0] + [1 + x for x in sg] + [1 + k, 1 + L])
                return T.reshape(n, c)
            sub_avgs = [[(0, rr) for rr in range(len(Rrep))], [(s, 0) for s in range(len(stab))]]
            if len(elems) > 1:
                Vs = decompose(n, elems, apply, sub_avgs, self.rng)
            else:
                Vs = [np.eye(n)]
            W = np.hstack(Vs)
            mtot = W.shape[1]
            Wr = W.reshape(R, Pn, mtot)
            offs = np.cumsum([0] + [V.shape[1] for V in Vs])
            # accumulate compressed images per variable orbit, per isotypic piece
            Wp = [[Wr[i][:, offs[ri]:offs[ri + 1]] for ri in range(len(Vs))] for i in range(R)]
            acc = {}
            CH = 64
            for e, (i, j, fam, a, b) in enumerate(ents):
                for o, S in imgs[e]:
                    key = (fam, o['off'])
                    if key not in acc:
                        acc[key] = [self.off[fam] + o['off'], [np.zeros((S.shape[0], V.shape[1], V.shape[1])) for V in Vs]]
                    tgt = acc[key][1]
                    for c0 in range(0, S.shape[0], CH):
                        Sc = S[c0:c0 + CH]
                        T1 = np.matmul(Sc, Wr[j][None])  # (nv, P, mtot)
                        T2 = np.matmul(Sc.transpose(0, 2, 1), Wr[i][None]) if i != j else None
                        for ri in range(len(Vs)):
                            a0, a1 = offs[ri], offs[ri + 1]
                            C = np.matmul(Wp[i][ri].T[None], T1[:, :, a0:a1])
                            if T2 is not None:
                                C = C + np.matmul(Wp[j][ri].T[None], T2[:, :, a0:a1])
                            tgt[ri][c0:c0 + CH] += C
            for ri, V in enumerate(Vs):
                m = V.shape[1]
                I_, J_, w_ = svec_index(m)
                rows_l, cols_l, vals_l = [], [], []
                for key, (c0, Cl) in acc.items():
                    Cb = Cl[ri]
                    Cb = 0.5 * (Cb + Cb.transpose(0, 2, 1))
                    sv = Cb[:, I_, J_] * w_[None]  # (nv, t)
                    nzv, nzt = np.nonzero(np.abs(sv) > 1e-13)
                    rows_l.append(nzt); cols_l.append(c0 + nzv); vals_l.append(sv[nzv, nzt])
                if not rows_l:
                    continue
                rr_ = np.concatenate(rows_l); cc_ = np.concatenate(cols_l); vv_ = np.concatenate(vals_l)
                if len(vv_) == 0:
                    continue
                A = sp.csr_matrix((vv_, (rr_, cc_)), shape=(len(I_), self.nvar))
                self.psd.append(dict(m=m, A=A, label=(label or (F, tuple(rows))), nu=nu, rho=ri))
                npieces += 1; maxm = max(maxm, m); tsum += len(I_)
        if self.verbose:
            log(f'  class F={F} rows={rows if len(rows) < 5 else str(len(rows))+" rows"} {label or ""}: '
                f'{npieces} PSD pieces, max {maxm}, svec rows {tsum}, {time.time()-t0:.1f}s')

    # ---------- assembly / solve
    def assemble(self):
        A_eq = sp.vstack(self.eq_rows + [sp.csr_matrix(self.tau[None, :])]).tocsr()
        b_eq = np.zeros(A_eq.shape[0]); b_eq[-1] = 1.0
        return A_eq, b_eq

    def reduce_equalities(self, A_eq, b_eq, max_entries=2.5e8):
        """Global rank reduction (QR on A^T) when affordable."""
        nr = A_eq.shape[0]
        if nr * self.nvar > max_entries:
            return A_eq, b_eq
        M = A_eq.toarray()
        Q, Rr, piv = sla.qr(M.T, mode='economic', pivoting=True)
        d = np.abs(np.diag(Rr))
        rk = int((d > 1e-9 * d[0]).sum())
        keep = np.sort(piv[:rk])
        if self.verbose:
            log(f'equalities: global rank {rk} of {nr}')
        return sp.csr_matrix(M[keep]), b_eq[keep]

    def stats(self):
        ms = [p['m'] for p in self.psd]
        nnz = sum(p['A'].nnz for p in self.psd)
        return dict(nvar=self.nvar, npsd=len(ms), maxm=max(ms) if ms else 0,
                    svec_rows=sum(m * (m + 1) // 2 for m in ms), nnz=nnz)

    def solve_clarabel(self, threads=1, verbose=True, max_iter=200, tol=1e-9, method=None, extra_lin=None):
        import clarabel
        A_eq, b_eq = self.assemble()
        A_eq, b_eq = self.reduce_equalities(A_eq, b_eq)
        blocks = [A_eq]; b = [b_eq]; cones = [clarabel.ZeroConeT(A_eq.shape[0])]
        if extra_lin:  # list of (row, rhs): row.x <= rhs  i.e. rhs - row.x >= 0
            Al = sp.csr_matrix(np.array([r for r, _ in extra_lin]))
            blocks.append(Al); b.append(np.array([v for _, v in extra_lin])); cones.append(clarabel.NonnegativeConeT(len(extra_lin)))
        for p in self.psd:
            blocks.append(-p['A']); b.append(np.zeros(p['A'].shape[0])); cones.append(clarabel.PSDTriangleConeT(p['m']))
        A = sp.vstack(blocks).tocsc()
        bb = np.concatenate(b)
        Pm = sp.csc_matrix((self.nvar, self.nvar))
        st = clarabel.DefaultSettings()
        st.verbose = verbose; st.max_iter = max_iter
        st.tol_gap_abs = tol; st.tol_gap_rel = tol; st.tol_feas = tol
        st.max_threads = threads
        if method:
            st.direct_solve_method = method
        if self.verbose:
            log(f'clarabel: {self.nvar} vars, {A.shape[0]} rows, nnz {A.nnz}, {len(self.psd)} PSD cones')
        t0 = time.time()
        solver = clarabel.DefaultSolver(Pm, self.c, A, bb, cones, st)
        sol = solver.solve()
        self.solve_time = time.time() - t0
        self.sol = sol
        self.solved_A = (A, bb, cones)
        return sol


# ------------------------------------------------------------------ variants
def tomar_classes(variant):
    """Tomar's relaxations at r = 4 (0-based replica indices)."""
    cl = []
    for T in [(), (3,), (0,), (0, 1)]:
        cl.append((T, ['aaab'])); cl.append((T, ['bbba']))
    for T in [(), (0,), (2,), (0, 1), (0, 2)]:
        cl.append((T, ['aabb']))
    cl.append(((3,), ['aaba', 'bbab']))
    fams = ['aaab', 'aabb', 'abbb']
    if variant == 'tomar1':
        return fams, cl
    cl.append(((2, 3), ['aaab', 'abbb']))
    if variant == 'tomar2':
        return fams, cl
    if variant == 'complete':
        fams = ['aaaa', 'aaab', 'aabb', 'abbb', 'bbbb']
        for T in [(), (3,), (2, 3)]:
            cl.append((T, ['aaaa'])); cl.append((T, ['bbbb']))
        cl.append(((3,), ['aaaa', 'aabb']))
        cl.append(((3,), ['bbbb', 'abba']))
        cl.append(((2, 3), ['aaaa', 'bbbb', 'abab']))
        return fams, cl
    if variant == 'full':  # every charge class of F = {}, {4}, {3,4}: strongest four-replica relaxation
        fams = ['aaaa', 'aaab', 'aabb', 'abbb', 'bbbb']
        return fams, all_classes(4, [(), (3,), (2, 3)])
    raise ValueError(variant)


def build(k, variant, t=0.5, d=3, verbose=True, seed=0):
    ns = (d,) * k + (2,)
    P = Problem(ns, 4, t)
    fams, cl = tomar_classes(variant)
    S = SDP(P, fams, verbose=verbose, seed=seed)
    S.set_objective()
    S.add_equalities()
    for F, rows in cl:
        S.add_class(F, rows)
    return S
