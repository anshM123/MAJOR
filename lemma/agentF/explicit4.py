"""Explicit cubic vectors behind the blocks that exclude D's witness.

For per-site O(3)-equivariant maps M_s : (C^3)^{(x)3} -> W_s, the vector Phi = ((x)_s M_s)(z (x) z (x) zbar) has Gram
entries <Phi|Phi'> = <psi21| (x)_s M_s^T M'_s |psi21>, a degree-6 moment (M^T M' lies in the Brauer span).
Families:
  vector maps (j = 1):   K12: x(x)y(x)w -> (x.y) w,  K13: -> (x.w) y,  K23: -> (y.w) x
      K13 at every site gives z itself; K13 on S and K23 on S^c gives Z_S Z_S^dag Z_S (reshaped).
  pseudo-tensor maps (j = 2, via epsilon):  T1: -> sym0[x (x) (y cross w)],  T2: -> sym0[y (x) (x cross w)].
We pin the degree-4 moments to D's witness and test PSD of Gram matrices of chosen families."""
import numpy as np, itertools, sys
import scipy.sparse as sp
import clarabel
from rep3 import Relax, DOPS, NM, DIAG2SLOT, MIDX
from witness_clar import witness_pins

eps = np.zeros((3, 3, 3))
for a, b, c in itertools.permutations(range(3)):
    eps[a, b, c] = np.linalg.det(np.eye(3)[[a, b, c]])
I3 = np.eye(3)


def vec_map(kind):
    M = np.zeros((3, 27))
    for i, j, k in itertools.product(range(3), repeat=3):
        col = i * 9 + j * 3 + k
        if kind == 'K12' and i == j: M[k, col] = 1
        if kind == 'K13' and i == k: M[j, col] = 1
        if kind == 'K23' and j == k: M[i, col] = 1
    return M


def ten_map(kind):
    M = np.zeros((9, 27))
    for i, j, k in itertools.product(range(3), repeat=3):
        col = i * 9 + j * 3 + k
        T = np.zeros((3, 3))
        if kind == 'T1':
            T = np.outer(I3[i], eps[:, j, k])  # x (x) (y x w)
        else:
            T = np.outer(I3[j], eps[:, i, k])
        T = 0.5 * (T + T.T) - np.trace(T) / 3 * I3
        M[:, col] = T.ravel()
    return M


MAPS = {k: vec_map(k) for k in ['K12', 'K13', 'K23']}
MAPS.update({k: ten_map(k) for k in ['T1', 'T2']})
Dflat = DOPS.reshape(NM, -1).T
COEF = {}
for a, A in MAPS.items():
    for b, B in MAPS.items():
        if A.shape[0] != B.shape[0]:
            continue
        X = A.T @ B
        c, *_ = np.linalg.lstsq(Dflat, X.ravel(), rcond=None)
        assert np.linalg.norm(Dflat @ c - X.ravel()) < 1e-9
        COEF[(a, b)] = c


def gram_rows(R, family):
    """family: list of tuples of map names (one per site). Returns list of (i,j,row over orbits)."""
    n = R.n
    orb = R.blk_orb['zzzb'].reshape([15] * n)
    out = []
    for i in range(len(family)):
        for j in range(i, len(family)):
            vec = np.ones(1)
            for s in range(n):
                vec = np.multiply.outer(vec, COEF[(family[i][s], family[j][s])]).ravel()
            out.append((i, j, np.bincount(orb.ravel(), weights=vec, minlength=R.norb)))
    return out


def test(R, families, pins, label):
    nx = R.norb + 1
    E = [(R.norm_orb, 1.0)] + [(o, 0.0) for o in R.zero_orbits] + [(o, float(v)) for o, v in pins.items()]
    Aeq = np.zeros((len(E), nx)); beq = np.zeros(len(E))
    for r, (o, v) in enumerate(E):
        Aeq[r, o] = 1; beq[r] = v
    As, bs, cones = [sp.csr_matrix(Aeq)], [beq], [clarabel.ZeroConeT(len(E))]
    t = np.zeros((1, nx)); t[0, -1] = 1
    As.append(sp.csr_matrix(t)); bs.append(np.array([1.0])); cones.append(clarabel.NonnegativeConeT(1))
    for fam in families:
        rows = gram_rows(R, fam)
        m = len(fam)
        rows.sort(key=lambda r: (r[1], r[0]))
        A = np.array([-(r[2]) * (1 if r[0] == r[1] else np.sqrt(2)) for r in rows])
        d = np.array([[1.0 if r[0] == r[1] else 0.0] for r in rows])
        As.append(sp.csr_matrix(np.hstack([A, d]))); bs.append(np.zeros(len(rows)))
        cones.append(clarabel.PSDTriangleConeT(m))
    q = np.zeros(nx); q[-1] = -1
    st = clarabel.DefaultSettings(); st.verbose = False
    sol = clarabel.DefaultSolver(sp.csc_matrix((nx, nx)), q, sp.vstack(As).tocsc(), np.concatenate(bs), cones, st).solve()
    print('%-62s margin %+.4e (%s)' % (label, -sol.obj_val, sol.status), flush=True)
    return -sol.obj_val


if __name__ == '__main__':
    R = Relax(4)
    pins, Qw = witness_pins(R)
    n = 4
    V3 = list(itertools.product(['K12', 'K13', 'K23'], repeat=n))
    V2 = list(itertools.product(['K13', 'K23'], repeat=n))
    fam21 = [tuple([t] + list(r)) for t in ['T1', 'T2'] for r in itertools.product(['K12', 'K13', 'K23'], repeat=n - 1)]
    fam21b = [tuple([t] + list(r)) for t in ['T1', 'T2'] for r in itertools.product(['K13', 'K23'], repeat=n - 1)]
    test(R, [V3], pins, 'all 81 vector-type cubic vectors (block 1111)')
    test(R, [fam21], pins, 'tensor at site 1 + vectors (block 2111, 54 vectors)')
    test(R, [V3, fam21], pins, 'both families')
    test(R, [V2, fam21], pins, 'vectors without z.z contractions (16) + 2111 family')
    test(R, [V3, fam21b], pins, '81 vectors + 2111 family without z.z (16)')
    test(R, [V2, fam21b], pins, '16 + 16 (no z.z contractions anywhere)')
