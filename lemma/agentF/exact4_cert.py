"""Stage 3: exact degree-6 certificate for Q_4 >= 0 on isotropic z (attempt).

  Q(z)|z|^2 = sum_k < N_k Z_k N_k^T , G_k(z) > + kappa |z|^6     (mod the isotropy ideal, after S_4-symmetrisation)

G_k(z): Gram matrices of explicit cubic vectors ((x)_s M_{t_s})(z (x) z (x) zbar) (exact4.py), Z_k >= 0 rational,
N_k rational bases of the complement of the zero-forced ranges, kappa >= 0.
Verification is in exact rational arithmetic."""
import numpy as np, pickle, glob, sys, time, itertools
from fractions import Fraction as Fr
from math import prod, lcm
import scipy.sparse as sp, clarabel
from exact4 import Exact, COEF, JFAM

X = Exact(4)
R = X.R
LJ = {3: 30, 2: 6, 1: 1, 0: 1}

# ---------- exact integer Gram coefficient tensors ----------
def exact_G(k):
    lam, tuples, B, G = X.blocks[k]
    L = prod(LJ[j] for j in lam)
    Gint = np.round(G * L)
    assert np.abs(G * L - Gint).max() < 1e-6
    return Gint.astype(np.int64), L

# ---------- zero-forced ranges ----------
known = pickle.load(open('exact4_zeros.pkl', 'rb'))['xs']
found = []
for fn in glob.glob('zero_search4_*.pkl'):
    found += [z for q, z in pickle.load(open(fn, 'rb')) if q < 1e-9]
xz = [x / x[R.norm_orb] for _, x in known] + [R.moments_from_z(z) for z in found]


def rat_nullbasis(S, f, den=60):
    """rational basis (columns) of the numerical null space of PSD S with dimension f."""
    m = S.shape[0]
    if f == 0:
        return None
    if f == m:
        return [[Fr(int(i == j)) for j in range(m)] for i in range(m)]
    w, V = np.linalg.eigh(S)
    V = V[:, :f]  # null directions
    # pivoted QR on V^T to choose f pivot rows
    import scipy.linalg as sl
    _, _, piv = sl.qr(V.T, pivoting=True)
    piv = sorted(piv[:f])
    N = V @ np.linalg.inv(V[piv, :])
    Nq = [[Fr(float(N[i, j])).limit_denominator(den) for j in range(f)] for i in range(m)]
    Nf = np.array([[float(v) for v in r] for r in Nq])
    err = np.abs(S @ Nf).max() / max(1, np.abs(S).max())
    return Nq, err


blocks = []
for k, (lam, tuples, B, G) in enumerate(X.blocks):
    S = sum(G @ x for x in xz); S = 0.5 * (S + S.T)
    ev = np.linalg.eigvalsh(S)
    rk = int((ev > 1e-7).sum()); m = G.shape[0]; f = m - rk
    if f == 0:
        continue
    out = rat_nullbasis(S, f)
    Nq, err = (out if isinstance(out, tuple) else (out, 0.0))
    Gint, L = exact_G(k)
    blocks.append(dict(k=k, lam=lam, m=m, f=f, Nq=Nq, Gint=Gint, L=L))
    print('block %s: size %d, free %d, rational null basis error %.1e' % (lam, m, f, err))

# reduced coefficient matrices  C_k^{(o)} = N^T G^{(o)} N  (float for the SDP)
for b in blocks:
    Nf = np.array([[float(v) for v in r] for r in b['Nq']])
    b['Nf'] = Nf
    b['C'] = np.einsum('ai,abo,bj->ijo', Nf, b['Gint'] / b['L'], Nf)

zero_set = set(int(o) for o in R.zero_orbits)
eq_orbs = [o for o in range(R.norb) if o not in zero_set]


def solve_reduced():
    # variables: svec(Z_k) for all k, kappa, t
    cols = []
    off = 0
    for b in blocks:
        f = b['f']; pr = [(a, c) for c in range(f) for a in range(c + 1)]
        b['pr'] = pr; b['off'] = off; off += len(pr)
    nk, nt = off, off + 1
    nv = off + 2
    # equalities: for o in eq_orbs: sum_k <Z_k, C_k^o> + kappa [o == norm] = obj_o
    Aeq = np.zeros((len(eq_orbs), nv)); beq = np.zeros(len(eq_orbs))
    for r, o in enumerate(eq_orbs):
        for b in blocks:
            C = b['C'][:, :, o]
            for t, (a, c) in enumerate(b['pr']):
                Aeq[r, b['off'] + t] = C[a, c] * (1 if a == c else np.sqrt(2))
        if o == R.norm_orb:
            Aeq[r, nk] = 1
        beq[r] = R.obj[o]
    As, bs, cones = [sp.csr_matrix(Aeq)], [beq], [clarabel.ZeroConeT(len(eq_orbs))]
    # kappa >= 0
    a = np.zeros((1, nv)); a[0, nk] = -1
    As.append(sp.csr_matrix(a)); bs.append(np.zeros(1)); cones.append(clarabel.NonnegativeConeT(1))
    # t <= 1
    a = np.zeros((1, nv)); a[0, nt] = 1
    As.append(sp.csr_matrix(a)); bs.append(np.ones(1)); cones.append(clarabel.NonnegativeConeT(1))
    # Z_k - t I in PSD:  s = svec(Z) - t svec(I)  ->  A = -I on svec(Z), +svec(I) on t
    for b in blocks:
        n_ = len(b['pr'])
        A = np.zeros((n_, nv))
        for t_, (a_, c_) in enumerate(b['pr']):
            A[t_, b['off'] + t_] = -1
            if a_ == c_:
                A[t_, nt] = 1
        As.append(sp.csr_matrix(A)); bs.append(np.zeros(n_))
        cones.append(clarabel.NonnegativeConeT(1) if b['f'] == 1 else clarabel.PSDTriangleConeT(b['f']))
    q = np.zeros(nv); q[nt] = -1
    st = clarabel.DefaultSettings(); st.verbose = False
    st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = 1e-11
    sol = clarabel.DefaultSolver(sp.csc_matrix((nv, nv)), q, sp.vstack(As).tocsc(), np.concatenate(bs), cones, st).solve()
    xv = np.array(sol.x)
    Zs = []
    for b in blocks:
        f = b['f']; Z = np.zeros((f, f))
        for t_, (a_, c_) in enumerate(b['pr']):
            v = xv[b['off'] + t_] / (1 if a_ == c_ else np.sqrt(2))
            Z[a_, c_] = Z[c_, a_] = v
        Zs.append(Z)
    return sol, Zs, xv[nk], xv[nt]


if __name__ == '__main__':
    sol, Zs, kappa, t = solve_reduced()
    print('reduced dual: status %s, kappa %.3e, min-eigenvalue margin t = %.4e' % (sol.status, kappa, t))
    pickle.dump(dict(Zs=Zs, kappa=kappa, t=t, blocks=[{kk: v for kk, v in b.items() if kk != 'C'} for b in blocks]),
                open('exact4_reduced.pkl', 'wb'))
