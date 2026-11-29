"""Four-replica (and general r-replica) moment relaxation for q_k(t, C) >= 0, rank C <= 2, in Schur-Weyl
full coordinates, solved by ADMM.

Factors: k sites of dimension d, plus Q = C^2.  Physical pair (a, b) in V = H (x) Q, Tr_H|a><a| = I_Q/2, |b| = 1,
C = sum_r a_r b_r^*.  Families X_f = E_g |f><f| for letter strings f = a^p b^q (sorted), as tensors in
(x)_l A_l(r) (HS-orthonormal coordinates from rep.Factor).

Constraints:
  - invariances: G_f = S_p x S_q (left and right), site permutations, transpose (X = X^T).
  - marginals: Tr_s X_f = m_{f minus s} (3-replica variables), Stiefel at a-replicas, Tr X_{a^{r-1} b} = 1.
  - Gram classes (F, s): PSD of the Gram matrix of rows u_x (x in strings with s(x)=s, conj on F).
Objective: c_t(X) = Tr[(Z_t on replicas (0, r-1)) X_{a^{r-1} b}] = q_k(t, C) for physical moments.
"""
import itertools, time, sys
import numpy as np
import rep

def apply_kron(mats, T):
    """Apply (x)_l mats[l] to tensor T (mode l)."""
    for l, M in enumerate(mats):
        if M is None:
            continue
        T = np.moveaxis(np.tensordot(M, T, axes=([1], [l])), 0, l)
    return T

def perm_to(f, alpha):
    """p with V_p|f> = |alpha>, i.e. alpha[p[j]] = f[j]."""
    p = [None] * len(f); used = set()
    for j, c in enumerate(f):
        for i, ca in enumerate(alpha):
            if i not in used and ca == c:
                p[j] = i; used.add(i); break
    return tuple(p)

class Relaxation:
    def __init__(self, ns, r=4, families=None, gram_classes=None, t=0.5, verbose=True):
        """ns = tuple of factor dims, last = Q (2). gram_classes: list of (F, rows) with rows a list of strings."""
        self.ns = tuple(ns); self.L = len(ns); self.r = r; self.t = t
        self.k = self.L - 1
        if families is None:
            families = ['a' * (r - q) + 'b' * q for q in range(r + 1)]
        self.fams = families
        self.fac = [rep.factor(n, r, ()) for n in ns]
        self.fac3 = [rep.factor(n, r - 1, ()) for n in ns]
        self.shape = tuple(f.dimB for f in self.fac)
        self.shape3 = tuple(f.dimB for f in self.fac3)
        self.verbose = verbose
        # sites with equal dims can be permuted
        self.site_groups = {}
        for l in range(self.k):
            self.site_groups.setdefault(ns[l], []).append(l)
        self._build_invariance()
        self._build_equalities()
        self.gram = []
        for F, rows in (gram_classes or []):
            self.add_gram(F, rows)
        self._build_objective()

    # ---------------- per-factor matrices -----------------
    def left_perm(self, l, p):
        f = self.fac[l]; n = self.ns[l]
        Vp = rep.perm_op(n, p)
        return rep.map_matrix(f, f, lambda X: Vp @ X)

    def right_perm(self, l, p):
        f = self.fac[l]; n = self.ns[l]
        Vp = rep.perm_op(n, p)
        return rep.map_matrix(f, f, lambda X: X @ Vp.T)

    def _build_invariance(self):
        r = self.r
        self.inv_mats = {}
        for fam in self.fams:
            p_ = fam.count('a')
            grp = [s + tuple(p_ + x for x in t) for s in itertools.permutations(range(p_))
                   for t in itertools.permutations(range(r - p_))]
            # projector average over left and right group actions = (avg left)(avg right)
            mats_l = [[self.left_perm(l, g) for l in range(self.L)] for g in grp]
            mats_r = [[self.right_perm(l, g) for l in range(self.L)] for g in grp]
            self.inv_mats[fam] = (grp, mats_l, mats_r)
        # transpose map per factor
        self.tr_mats = [rep.map_matrix(f, f, lambda X: X.T) for f in self.fac]
        self.tr_mats3 = [rep.map_matrix(f, f, lambda X: X.T) for f in self.fac3]
        # group projectors for 3-replica variables
        self.inv3 = {}
        for fam in self.fams3():
            p_ = fam.count('a'); r3 = r - 1
            grp = [s + tuple(p_ + x for x in t) for s in itertools.permutations(range(p_))
                   for t in itertools.permutations(range(r3 - p_))]
            ml = []; mr = []
            for l, f in enumerate(self.fac3):
                n = self.ns[l]
                ml.append([rep.map_matrix(f, f, (lambda Vp: (lambda X: Vp @ X))(rep.perm_op(n, g))) for g in grp])
                mr.append([rep.map_matrix(f, f, (lambda Vp: (lambda X: X @ Vp.T))(rep.perm_op(n, g))) for g in grp])
            ml = [[ml[l][gi] for l in range(self.L)] for gi in range(len(grp))]
            mr = [[mr[l][gi] for l in range(self.L)] for gi in range(len(grp))]
            self.inv3[fam] = (ml, mr)

    def fams3(self):
        s = set()
        for fam in self.fams:
            for j in range(self.r):
                s.add(''.join(sorted(fam[:j] + fam[j + 1:])))
        return sorted(s, reverse=True)

    def sym_sites(self, T):
        out = np.zeros_like(T); cnt = 0
        groups = list(self.site_groups.values())
        perms_per_group = [list(itertools.permutations(g)) for g in groups]
        for combo in itertools.product(*perms_per_group):
            axes = list(range(T.ndim))
            for g, pg in zip(groups, combo):
                for src, dst in zip(g, pg):
                    axes[dst] = src
            out += T.transpose(axes); cnt += 1
        return out / cnt

    @staticmethod
    def group_avg(matlist, T):
        if len(matlist) == 1:
            return T
        out = np.zeros_like(T)
        for mats in matlist:
            out += apply_kron(mats, T)
        return out / len(matlist)

    def proj_inv_family(self, fam, T):
        grp, ml, mr = self.inv_mats[fam]
        T = self.group_avg(ml, T); T = self.group_avg(mr, T)
        T = 0.5 * (T + apply_kron(self.tr_mats, T))
        return self.sym_sites(T)

    def proj_inv_3(self, fam, T):
        ml, mr = self.inv3[fam]
        T = self.group_avg(ml, T); T = self.group_avg(mr, T)
        T = 0.5 * (T + apply_kron(self.tr_mats3, T))
        return self.sym_sites(T)

    # ---------------- equalities -----------------
    def _build_equalities(self):
        r = self.r
        self.ptr = {}   # (l, s) -> matrix A(r) -> A(r-1)
        for l, (f, f3) in enumerate(zip(self.fac, self.fac3)):
            n = self.ns[l]
            for s in range(r):
                self.ptr[(l, s)] = rep.map_matrix(f, f3, rep.ptrace(n, r, s))
        # Stiefel at replica s: sites: ptrace_s ; Q: id - 1/2 * insert_I_s o ptrace_s  (Q stays r replicas)
        lq = self.L - 1
        fq, fq3 = self.fac[lq], self.fac3[lq]
        self.stiefQ = {}
        for s in range(r):
            ins = rep.map_matrix(fq3, fq, rep.insert_identity(2, r, s))
            self.stiefQ[s] = np.eye(fq.dimB) - 0.5 * ins @ self.ptr[(lq, s)]
        # list of equality operators: each is (fam, mats, target) where target is ('m', fam3) or ('zero', shape)
        self.eqs = []
        for fam in self.fams:
            seen = set()
            for s in range(r):
                g = fam[:s] + fam[s + 1:]
                if fam[s] in seen:
                    continue
                seen.add(fam[s])
                mats = [self.ptr[(l, s)] for l in range(self.L)]
                self.eqs.append(('marg', fam, mats, g))
            if 'a' in fam:
                s = fam.index('a')
                mats = [self.ptr[(l, s)] for l in range(self.L - 1)] + [self.stiefQ[s]]
                self.eqs.append(('stief', fam, mats, None))
        self.m_fams = self.fams3()

    # ---------------- Gram classes -----------------
    def add_gram(self, F, rows):
        r = self.r; F = tuple(sorted(F))
        facF = [rep.factor(n, r, F) for n in self.ns]
        entries = []  # (i, j, fam, mats, weight)
        for i, x in enumerate(rows):
            for j, y in enumerate(rows):
                if j < i:
                    continue
                alpha = ''.join(y[s] if s in F else x[s] for s in range(r))
                beta = ''.join(x[s] if s in F else y[s] for s in range(r))
                fam = ''.join(sorted(alpha, reverse=False))
                fam = 'a' * alpha.count('a') + 'b' * alpha.count('b')
                assert sorted(beta) == sorted(alpha), (x, y, F)
                p = perm_to(fam, alpha); q = perm_to(fam, beta)
                mats = []
                for l, n in enumerate(self.ns):
                    Vp = rep.perm_op(n, p); Vq = rep.perm_op(n, q)
                    mats.append(rep.map_matrix(self.fac[l], facF[l],
                                (lambda Vp, Vq: (lambda X: rep.partial_transpose(Vp @ X @ Vq.T, n, r, F)))(Vp, Vq)))
                w = 1.0 if i == j else np.sqrt(2.0)
                entries.append((i, j, fam, mats, w))
        # block list for the codomain
        blk = [f.blockslices() for f in facF]
        nu_list = list(itertools.product(*[range(len(b)) for b in blk]))
        self.gram.append(dict(F=F, rows=rows, entries=entries, blk=blk, nu=nu_list, R=len(rows)))

    def gram_forward(self, g, X):
        return [w * apply_kron(mats, X[fam]) for (i, j, fam, mats, w) in g['entries']]

    def gram_adjoint(self, g, Ys, out):
        for (i, j, fam, mats, w), Y in zip(g['entries'], Ys):
            out[fam] += w * apply_kron([M.T for M in mats], Y)

    def gram_project(self, g, Ys, return_min=False):
        """Project the Gram class (given by weighted entries) onto PSD, in place; returns min eigenvalue."""
        R = g['R']; blk = g['blk']
        idx = {}
        for e, (i, j, fam, mats, w) in enumerate(g['entries']):
            idx[(i, j)] = e
        mins = np.inf
        for nu in g['nu']:
            sl = tuple(slice(blk[l][b][0], blk[l][b][0] + blk[l][b][1] ** 2) for l, b in enumerate(nu))
            ms = [blk[l][b][1] for l, b in enumerate(nu)]
            P = int(np.prod(ms))
            L = len(ms)
            perm_axes = [2 * l for l in range(L)] + [2 * l + 1 for l in range(L)]
            Mbig = np.zeros((R * P, R * P))
            for (i, j), e in idx.items():
                S = Ys[e][sl].reshape([x for m in ms for x in (m, m)]).transpose(perm_axes).reshape(P, P)
                w = g['entries'][e][4]
                S = S / w
                Mbig[i * P:(i + 1) * P, j * P:(j + 1) * P] = S
                if i != j:
                    Mbig[j * P:(j + 1) * P, i * P:(i + 1) * P] = S.T
            Mbig = 0.5 * (Mbig + Mbig.T)
            ev, U = np.linalg.eigh(Mbig)
            mins = min(mins, ev[0])
            if return_min:
                continue
            if ev[0] >= 0:
                continue
            ev = np.maximum(ev, 0)
            Mp = (U * ev) @ U.T
            inv_axes = np.argsort(perm_axes)
            for (i, j), e in idx.items():
                S = Mp[i * P:(i + 1) * P, j * P:(j + 1) * P]
                w = g['entries'][e][4]
                Ys[e][sl] = (w * S).reshape([m for m in ms] * 2).transpose(inv_axes).reshape([m * m for m in ms])
        return mins

    # ---------------- objective -----------------
    def _build_objective(self):
        r = self.r; t = self.t
        fam = 'a' * (r - 1) + 'b'
        self.obj_fam = fam
        zs = []
        sw = tuple([r - 1] + list(range(1, r - 1)) + [0])  # transposition (0, r-1)
        for l, n in enumerate(self.ns):
            V = rep.perm_op(n, sw)
            I = np.eye(n ** r)
            Z = (I - t * V) if l < self.L - 1 else V
            zs.append(self.fac[l].coords(Z))
        c = zs[0]
        for z in zs[1:]:
            c = np.multiply.outer(c, z)
        self.cvec = c
        # normalisation functional: Tr X  -> coords of identity
        ids = [self.fac[l].coords(np.eye(n ** r)) for l, n in enumerate(self.ns)]
        tau = ids[0]
        for z in ids[1:]:
            tau = np.multiply.outer(tau, z)
        self.tauvec = tau

    def objective(self, X):
        return float(np.sum(self.cvec * X[self.obj_fam]))

    # ---------------- physical moments (validation, small k) -----------------
    def physical(self, a, b):
        """Moments of a physical pair (a, b): a, b arrays of shape ns (complex)."""
        X = {}
        for fam in self.fams:
            vecs = [a if c == 'a' else b for c in fam]
            X[fam] = self._moment(vecs)
        m = {}
        for fam in self.m_fams:
            vecs = [a if c == 'a' else b for c in fam]
            m[fam] = self._moment(vecs, three=True)
        return X, m

    def _moment(self, vecs, three=False):
        fac = self.fac3 if three else self.fac
        r = len(vecs)
        L = self.L
        u = vecs[0]
        for v in vecs[1:]:
            u = np.multiply.outer(u, v)
        # axes: (rep0: l0..lL-1, rep1: ...), reorder to (l0: rep0..rep_{r-1}, l1: ...)
        axes = [rr * L + l for l in range(L) for rr in range(r)]
        u = u.transpose(axes).reshape([self.ns[l] ** r for l in range(L)])
        R = None
        # contract factor by factor: keep (k_1..k_{l}, J_rest, I_rest)
        ket = u; bra = u.conj()
        # T[k..., J_rest, I_rest]
        T = np.einsum('kij,i...,j...->k...', fac[0].Bstack, bra, ket) if False else None
        # do it explicitly with reshape
        N0 = self.ns[0] ** r
        rest = int(np.prod(u.shape[1:]))
        bra2 = bra.reshape(N0, rest); ket2 = ket.reshape(N0, rest)
        # T[k, rest_bra, rest_ket] = sum_{i,j} bra[i,rb] B[k,i,j] ket[j,rk]
        T = np.einsum('ia,kij,jb->kab', bra2, fac[0].Bstack, ket2, optimize=True)
        dims = [self.ns[l] ** r for l in range(1, L)]
        for l in range(1, L):
            Nl = dims[0]; restd = int(np.prod(dims[1:])) if len(dims) > 1 else 1
            T = T.reshape(T.shape[:-2] + (Nl, restd, Nl, restd))
            T = np.einsum('...iajb,kij->...kab', T, fac[l].Bstack, optimize=True)
            dims = dims[1:]
        T = T.reshape(T.shape[:-2])
        T = T.real
        T = 0.5 * (T + apply_kron(self.tr_mats3 if three else self.tr_mats, T))
        return self.sym_sites(T)

# ---------------- helpers to define standard Gram classes -----------------
def strings(r):
    return [''.join(s) for s in itertools.product('ab', repeat=r)]

def charge(x, F):
    return sum(1 for s, c in enumerate(x) if c == 'a' and s not in F) - sum(1 for s, c in enumerate(x) if c == 'a' and s in F)

def all_gram_classes(r, Fs):
    out = []
    for F in Fs:
        bys = {}
        for x in strings(r):
            bys.setdefault(charge(x, F), []).append(x)
        for s, rows in sorted(bys.items()):
            out.append((F, rows))
    return out
