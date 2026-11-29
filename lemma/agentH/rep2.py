"""Agent H: two-replica (degree-4) O(3)^n-twirled moment LP (D's LP, rebuilt in diagram form) plus general
degree-4 localizers E_L[q_{n-1}(C'(z))] >= 0 coming from EP_{n-1}, C' = sum_t a_t b_t^dag of rank <= 2 with
product-structured linear factors in z or zbar (the last site is sliced).

Slots: a0 a1 = z, b0 b1 = zbar.  Matchings: ID=(a0b0)(a1b1), SW=(a0b1)(a1b0), DD=(a0a1)(b0b1).
"""
import numpy as np, itertools
import scipy.sparse as sp

M4 = [((0, 2), (1, 3)), ((0, 3), (1, 2)), ((0, 1), (2, 3))]
ID, SW, DD = 0, 1, 2
NM4 = 3


def _loops(m1, m2, npts=4):
    adj = {}
    for a, b in list(m1) + list(m2):
        adj.setdefault(a, []).append(b); adj.setdefault(b, []).append(a)
    seen = set(); c = 0
    for s in range(npts):
        if s in seen:
            continue
        c += 1; st = [s]
        while st:
            v = st.pop()
            if v in seen:
                continue
            seen.add(v); st.extend(adj[v])
    return c


GRAM4 = np.array([[3.0 ** _loops(M4[i], M4[j]) for j in range(3)] for i in range(3)])
GINV4 = np.linalg.inv(GRAM4)
_IDX4 = np.array(list(itertools.product(range(3), repeat=4)))
MMAT4 = np.zeros((3, 81))
for m in range(3):
    ok = np.ones(81, bool)
    for (p, q) in M4[m]:
        ok &= _IDX4[:, p] == _IDX4[:, q]
    MMAT4[m, ok] = 1

# relabelling: swap a0<->a1 (with b0<->b1 simultaneously gives same), conj a<->b.
# ID, SW, DD are each invariant under (a0a1)(b0b1); under (a0 a1) alone: ID<->SW, DD fixed.
# Under conj (a_i<->b_i): ID->ID, SW->SW, DD->DD.  So the only identification is the global
# swap of replicas on the z side alone (a0<->a1, b fixed), which maps ID<->SW at every site at once,
# and site permutations.


class Relax2:
    def __init__(self, n):
        self.n = n
        T = np.array(list(itertools.product(range(3), repeat=n)), dtype=np.int64)
        w = 3 ** np.arange(n)[::-1]
        sw = np.array([SW, ID, DD])
        c1 = np.sort(T, axis=1) @ w
        c2 = np.sort(sw[T], axis=1) @ w
        codes = np.minimum(c1, c2)
        uniq, inv = np.unique(codes, return_inverse=True)
        self.norb = len(uniq); self.inv = inv; self.T = T; self.w = w
        self.norm = self.orb([ID] * n)
        self.iso = self.orb([DD] * n)
        # objective Q = 1/2 sum_K (-1/2)^{n-|K|} [L(SW_K) - L(DD_K)]
        self.obj = np.zeros(self.norb)
        self.objp = np.zeros(self.norb)
        for r in range(n + 1):
            for K in itertools.combinations(range(n), r):
                cf = (-0.5) ** (n - r) / 2
                tA = [SW if s in K else ID for s in range(n)]
                tB = [DD if s in K else ID for s in range(n)]
                self.obj[self.orb(tA)] += cf; self.obj[self.orb(tB)] -= cf
                self.objp[self.orb(tA)] += cf; self.objp[self.orb(tB)] += cf
        # sector constraints: zz block (I,F,D) = (ID,SW,DD); zzbar block (I,F,D) = (ID,DD,SW)
        Ej = {0: np.array([0, 0, 1 / 3]), 1: np.array([0.5, -0.5, 0]), 2: np.array([0.5, 0.5, -1 / 3])}
        rows = []
        for blk in ('zz', 'zzb'):
            perm = [0, 1, 2] if blk == 'zz' else [0, 2, 1]
            for tau in itertools.combinations_with_replacement(range(3), n):
                vec = np.zeros(3 ** n)
                # tensor product of per-site coefficient vectors in (I,F,D) -> diagram index
                coef = np.ones(1)
                for j in tau:
                    e = np.zeros(3)
                    for k in range(3):
                        e[perm[k]] = Ej[j][k]
                    coef = np.kron(coef, e)
                r = np.zeros(self.norb)
                np.add.at(r, inv, coef)
                rows.append(r)
        self.sec = np.array(rows)

    def orb(self, t):
        return self.inv[np.array(t) @ self.w]

    def moments_from_z(self, z):
        n = self.n
        acc = np.zeros(self.norb); cnt = np.zeros(self.norb)
        Z = z.reshape([3] * n)
        val = np.zeros(3 ** n)
        letters = 'abcdefghijklmnopqrstuvwxyz'
        for idx, t in enumerate(self.T):
            lab = {}; li = 0
            for s in range(n):
                for (p, q) in M4[t[s]]:
                    lab[(s, p)] = letters[li]; lab[(s, q)] = letters[li]; li += 1
            subs = [''.join(lab[(s, p)] for s in range(n)) for p in range(4)]
            val[idx] = np.real(np.einsum(','.join(subs) + '->', Z, Z, Z.conj(), Z.conj()))
        np.add.at(acc, self.inv, val); np.add.at(cnt, self.inv, 1)
        return acc / cnt

    def full(self, x):
        return np.asarray(x)[self.inv].reshape([3] * self.n)


def beta4(T):
    return GINV4 @ (MMAT4 @ T.reshape(-1))


def contract(Lf, betas):
    T = Lf.astype(complex)
    for b in betas:
        T = np.tensordot(b, T, axes=([0], [0]))
    return T


class F2:
    """linear factor: per-old-site 3x3 maps, last-site row; applied to z (conj=False) or zbar (conj=True)."""

    def __init__(self, mats, row, conj=False):
        self.mats = [np.asarray(M, complex) for M in mats]
        self.row = None if row is None else np.asarray(row, complex); self.conj = conj

    def bar(self):
        return F2([M.conj() for M in self.mats], None if self.row is None else self.row.conj(), not self.conj)


def q_loc_terms(C_terms, nold):
    """Yields (coef, per-site 4-slot tensors) for E[q_{nold}(C')], C' = sum s_t a_t b_t^dag."""
    for r in range(nold + 1):
        for J in itertools.combinations(range(nold), r):
            cfJ = (-0.5) ** r
            for (s1, a1, b1) in C_terms:
                for (s2, a2, b2) in C_terms:
                    fs = [a2.bar(), b2, a1, b1.bar()]
                    zpos = [i for i, f in enumerate(fs) if not f.conj]
                    bpos = [i for i, f in enumerate(fs) if f.conj]
                    if len(zpos) != 2:
                        continue
                    order = zpos + bpos
                    tens = []
                    for s in range(nold):
                        if s in J:
                            ex = 'pA,qB,qC,pD->'   # a1-bbar1 (2,3) and abar2-b2 (0,1)
                            ex = 'pA,pB,qC,qD->'
                        else:
                            ex = 'pA,qB,pC,qD->'   # a1-abar2 (2,0), bbar1-b2 (3,1)
                        ex = ex + ''.join('ABCD'[order[k]] for k in range(4))
                        tens.append(np.einsum(ex, *[f.mats[s] for f in fs]))
                    if fs[0].row is not None:
                        rows = [f.row for f in fs]
                        tens.append(np.einsum('A,B,C,D->ABCD', *[rows[order[k]] for k in range(4)]))
                    yield cfJ * np.conj(s2) * s1, tens


def q_loc_value(Lf, C_terms):
    nold = len(C_terms[0][1].mats)
    tot = 0
    for cf, tens in q_loc_terms(C_terms, nold):
        tot += cf * contract(Lf, [beta4(T) for T in tens])
    return tot


def q_loc_row(R, C_terms):
    """linear functional (norb,) for E[q(C')]  (real part)."""
    nold = len(C_terms[0][1].mats)
    out = np.zeros(R.norb, complex)
    for cf, tens in q_loc_terms(C_terms, nold):
        bt = [beta4(T) for T in tens]
        P = np.ones(1, complex)
        for b in bt:
            P = np.kron(P, b)
        np.add.at(out, R.inv, cf * P)
    return out.real


def solve_lp(R, obj=None, extra=(), iso=True):
    from scipy.optimize import linprog
    A_ub = -R.sec
    b_ub = np.zeros(len(A_ub))
    if len(extra):
        A_ub = np.vstack([A_ub, -np.array(extra)]); b_ub = np.zeros(len(A_ub))
    A_eq = [np.eye(R.norb)[R.norm]]; b_eq = [1.0]
    if iso:
        A_eq.append(np.eye(R.norb)[R.iso]); b_eq.append(0.0)
    res = linprog(R.obj if obj is None else obj, A_ub=A_ub, b_ub=b_ub, A_eq=np.array(A_eq), b_eq=b_eq,
                  bounds=[(None, None)] * R.norb, method='highs')
    return res
