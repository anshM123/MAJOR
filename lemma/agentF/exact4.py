"""Toward an exact degree-6 certificate for Q_4 >= 0 (isotropic z), charge-1 block psi = z (x) z (x) zbar.

Stage 1 (this file): rational formulation.
  Per site, rational O(3)-equivariant maps out of V^{(x)3}, one family per irrep type j:
     j=3: P3 (projector onto Sym^3_0);  j=2: T1, T2 (sym0[x (x) (y cross w)], sym0[y (x) (x cross w)]);
     j=1: K12, K13, K23 (contractions);  j=0: eps.
  Block lambda (sorted) = Gram of the vectors (x)_s M_{i_s} psi, reduced by the global replica swap 1<->2
  (a signed permutation of the family indices: K13<->K23, T1<->T2, eps -> -eps).
  Gram entries are integer/rational combinations of the orbit moments.
Stage 2: exact moments of known zeros -> exact kernels -> facially reduced dual -> rounding -> exact check.
"""
import numpy as np, itertools, sys, pickle, time
from fractions import Fraction as Fr
from math import prod
import scipy.sparse as sp, clarabel
from rep3 import Relax, DOPS, NM, MATCH

eps3 = np.zeros((3, 3, 3))
for p in itertools.permutations(range(3)):
    eps3[p] = np.linalg.det(np.eye(3)[list(p)])
I3 = np.eye(3)


def idx3(i, j, k):
    return i * 9 + j * 3 + k


def family():
    F = {}
    # j = 1
    for name in ['K12', 'K13', 'K23']:
        M = np.zeros((3, 27))
        for i, j, k in itertools.product(range(3), repeat=3):
            if name == 'K12' and i == j: M[k, idx3(i, j, k)] = 1
            if name == 'K13' and i == k: M[j, idx3(i, j, k)] = 1
            if name == 'K23' and j == k: M[i, idx3(i, j, k)] = 1
        F[name] = M
    # j = 2
    for name in ['T1', 'T2']:
        M = np.zeros((9, 27))
        for i, j, k in itertools.product(range(3), repeat=3):
            if name == 'T1':
                T = np.outer(I3[i], eps3[:, j, k])
            else:
                T = np.outer(I3[j], eps3[:, i, k])
            T = 0.5 * (T + T.T) - np.trace(T) / 3 * I3
            M[:, idx3(i, j, k)] = T.ravel()
        F[name] = M
    # j = 0
    F['E'] = eps3.reshape(1, 27)
    # j = 3 : projector onto Sym^3_0
    S = np.zeros((27, 27))
    for p in itertools.permutations(range(3)):
        for i, j, k in itertools.product(range(3), repeat=3):
            t = (i, j, k)
            S[idx3(*[t[p[r]] for r in range(3)]), idx3(i, j, k)] += 1 / 6
    # trace part of Sym^3: vectors sym(delta (x) e_a); orthogonal projector onto their span
    Tv = []
    for a in range(3):
        v = np.zeros(27)
        for b in range(3):
            v[idx3(b, b, a)] += 1; v[idx3(b, a, b)] += 1; v[idx3(a, b, b)] += 1
        Tv.append(v)
    Tv = np.array(Tv).T
    Ptr = Tv @ np.linalg.inv(Tv.T @ Tv) @ Tv.T
    F['P3'] = S - Ptr
    return F


FAM = family()
JFAM = {3: ['P3'], 2: ['T1', 'T2'], 1: ['K12', 'K13', 'K23'], 0: ['E']}
SWAP = {'P3': ('P3', 1), 'T1': ('T2', 1), 'T2': ('T1', 1), 'K12': ('K12', 1), 'K13': ('K23', 1),
        'K23': ('K13', 1), 'E': ('E', -1)}
Dflat = DOPS.reshape(NM, -1).T


def to_frac_vec(c, den=2000):
    return [Fr(float(v)).limit_denominator(den) for v in c]


# exact per-site coefficients of M_a^T M_b in the diagram basis
COEF = {}
for j, names in JFAM.items():
    for a in names:
        for b in names:
            X = FAM[a].T @ FAM[b]
            c, *_ = np.linalg.lstsq(Dflat, X.ravel(), rcond=None)
            assert np.linalg.norm(Dflat @ c - X.ravel()) < 1e-10
            cf = to_frac_vec(c)
            assert np.linalg.norm(Dflat @ np.array([float(v) for v in cf]) - X.ravel()) < 1e-12
            COEF[(a, b)] = cf
# check the swap rule numerically:  M_a (F12) = sign * M_{a'}
P12 = np.zeros((27, 27))
for i, j, k in itertools.product(range(3), repeat=3):
    P12[idx3(j, i, k), idx3(i, j, k)] = 1
for a, (b, sg) in SWAP.items():
    assert np.allclose(FAM[a] @ P12, sg * FAM[b]), a


class Exact:
    def __init__(self, n=4):
        self.n = n
        self.R = Relax(n, verbose=False)
        R = self.R
        self.orb = R.blk_orb['zzzb']
        self.blocks = []
        for lam in itertools.combinations_with_replacement([3, 2, 1, 0], n):
            tuples = list(itertools.product(*[JFAM[j] for j in lam]))
            tid = {t: i for i, t in enumerate(tuples)}
            # swap-symmetric reduced basis (rational: columns e_t + sign e_t')
            cols, seen = [], set()
            for t in tuples:
                if t in seen: continue
                t2 = tuple(SWAP[a][0] for a in t); sg = prod(SWAP[a][1] for a in t)
                seen.add(t); seen.add(t2)
                v = np.zeros(len(tuples)); v[tid[t]] += 1; v[tid[t2]] += sg
                if np.abs(v).sum() > 0:
                    cols.append(v)
            if not cols: continue
            B = np.array(cols).T
            # raw Gram coefficient tensor: for each pair (t,u) a row over orbits
            m = len(tuples)
            raw = np.zeros((m, m, R.norb))
            for i, t in enumerate(tuples):
                for k in range(i, m):
                    u = tuples[k]
                    vec = np.ones(1)
                    for s in range(n):
                        vec = np.multiply.outer(vec, np.array([float(v) for v in COEF[(t[s], u[s])]])).ravel()
                    row = np.bincount(self.orb, weights=vec, minlength=R.norb)
                    raw[i, k] = row; raw[k, i] = row
            G = np.einsum('ia,iko,kb->abo', B, raw, B)
            # drop zero-rank directions (columns whose Gram vanishes identically)
            self.blocks.append((lam, tuples, B, G))
        print('exact formulation: %d blocks, sizes %s' % (len(self.blocks), [b[3].shape[0] for b in self.blocks]))

    def gram(self, x, k):
        return self.blocks[k][3] @ x

    def solve(self, kernels=None, eps=1e-10):
        """primal min Q; returns sol and per-block dual matrices.  kernels: per block basis N (cols) to which the
        DUAL is restricted is handled in solve_dual; here plain primal."""
        R = self.R; nx = R.norb
        E = [(R.norm_orb, 1.0)] + [(o, 0.0) for o in R.zero_orbits]
        Aeq = np.zeros((len(E), nx)); beq = np.zeros(len(E))
        for r, (o, v) in enumerate(E):
            Aeq[r, o] = 1; beq[r] = v
        As, bs, cones, meta = [sp.csr_matrix(Aeq)], [beq], [clarabel.ZeroConeT(len(E))], []
        for k, (lam, tuples, B, G) in enumerate(self.blocks):
            r = G.shape[0]
            pr = [(a, c) for c in range(r) for a in range(c + 1)]
            rows = np.array([G[a, c] * (1 if a == c else np.sqrt(2)) for (a, c) in pr])
            As.append(sp.csr_matrix(-rows)); bs.append(np.zeros(len(pr)))
            cones.append(clarabel.NonnegativeConeT(1) if r == 1 else clarabel.PSDTriangleConeT(r))
            meta.append((k, r, pr))
        st = clarabel.DefaultSettings(); st.verbose = False
        st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = eps
        sol = clarabel.DefaultSolver(sp.csc_matrix((nx, nx)), R.obj, sp.vstack(As).tocsc(), np.concatenate(bs),
                                     cones, st).solve()
        z = np.array(sol.z); off = len(E); Ys = []
        for (k, r, pr) in meta:
            Y = np.zeros((r, r))
            for t, (a, c) in enumerate(pr):
                v = z[off + t] / (1 if a == c else np.sqrt(2))
                Y[a, c] = Y[c, a] = v
            off += len(pr); Ys.append(Y)
        return sol, Ys


if __name__ == '__main__':
    X = Exact(4)
    sol, Ys = X.solve()
    print('explicit-family SDP: status %s primal %.3e dual %.3e' % (sol.status, sol.obj_val, sol.obj_val_dual))
    for k, Y in enumerate(Ys):
        ev = np.linalg.eigvalsh(Y)
        print('  block %s size %d : dual eigs > 1e-5*max: %d, min %.2e max %.2e' % (
            X.blocks[k][0], Y.shape[0], (ev > 1e-5 * ev.max()).sum() if ev.max() > 0 else 0, ev.min(), ev.max()))
    with open('exact4_stage1.pkl', 'wb') as f:
        pickle.dump({'x': np.array(sol.x), 'Ys': Ys}, f)
