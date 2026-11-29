"""Agent H: three-replica relaxation (F's rep3) + localizing constraints from the (n-1)-site statement.

Localizer (slice type): for c in C^3 (slice vector at the last site) and u in C^3,
    ell_pm(c, u) = E[ Q^pm_{n-1}(x_c) * ||(I (x) <u|) z||^2 ],   x_c = sum_k c_k z_{., k},
which is >= 0 for every genuine measure on z if EP_{n-1} holds (Q^- of a non-isotropic x is
q(P_x - P_xbar)/4 >= 0, Q^+ = q(P_x + P_xbar)/4 >= 0).  In u it is a Hermitian form u^* m(c) u, so the
constraint is the 3x3 PSD condition m_pm(c) >= 0.  Site-n O(3) invariance of L is used through the
Weingarten projection of the site-n slot tensor onto the span of the 15 matchings (exact, FFT for O(3)).
"""
import numpy as np, itertools, sys, time
sys.path.insert(0, '/home/user/MAJOR/lemma/agentF')
from rep3 import Relax, MATCH, MIDX, NM, ID
import scipy.sparse as sp
import clarabel

A_in = MIDX[((0, 4), (1, 3), (2, 5))]
B_in = MIDX[((0, 1), (2, 5), (3, 4))]


def loops(m1, m2):
    adj = {}
    for a, b in list(m1) + list(m2):
        adj.setdefault(a, []).append(b); adj.setdefault(b, []).append(a)
    seen = set(); c = 0
    for s in range(6):
        if s in seen:
            continue
        c += 1
        st = [s]
        while st:
            v = st.pop()
            if v in seen:
                continue
            seen.add(v); st.extend(adj[v])
    return c


GRAM = np.array([[3.0 ** loops(MATCH[i], MATCH[j]) for j in range(NM)] for i in range(NM)])
GINV = np.linalg.inv(GRAM)


def beta_of(vecs):
    """vecs: 6 vectors (slot 0..5 = a0 a1 a2 b0 b1 b2).  Twirl coefficients of their product tensor."""
    t = np.array([np.prod([vecs[p] @ vecs[q] for (p, q) in MATCH[m]]) for m in range(NM)])
    return GINV @ t


def site_matrix_betas(c, sign_slots=None):
    """betas for the 3x3 localizer entries (k,l): slot a0,a1 <- c ; b0,b1 <- conj(c); a2 <- e_k ; b2 <- e_l."""
    E = np.eye(3)
    out = np.zeros((3, 3, NM), complex)
    for k in range(3):
        for l in range(3):
            out[k, l] = beta_of([c, c, E[k], c.conj(), c.conj(), E[l]])
    return out


def loc_functional(R, betas, sign):
    """returns complex array (3,3,norb): entries of m(c) as linear functionals of the orbit moments.
    sign = -1 for Q^-, +1 for Q^+ on the first n-1 sites (sliced site = last)."""
    n = R.n
    nn = n - 1
    F = np.zeros(betas.shape[:2] + (R.norb,), complex)
    for r in range(nn + 1):
        for K in itertools.combinations(range(nn), r):
            cf = (-0.5) ** (nn - r) / 2
            tA = [A_in if s in K else ID for s in range(nn)]
            tB = [B_in if s in K else ID for s in range(nn)]
            for m in range(NM):
                oA = R.orbit_of(tA + [m]); oB = R.orbit_of(tB + [m])
                F[:, :, oA] += cf * betas[:, :, m]
                F[:, :, oB] += sign * cf * betas[:, :, m]
    return F


def herm_to_real(F):
    """complex (k,l,norb) Hermitian-valued functional -> real (2k,2k,norb) [[Re,-Im],[Im,Re]]."""
    Re, Im = F.real, F.imag
    top = np.concatenate([Re, -Im], axis=1)
    bot = np.concatenate([Im, Re], axis=1)
    return np.concatenate([top, bot], axis=0)


def svec_rows(M):
    """M: (s,s,norb) symmetric -> rows in Clarabel svec order (upper triangle col-major, offdiag*sqrt2)."""
    s = M.shape[0]
    rows = []
    for c in range(s):
        for a in range(c + 1):
            rows.append(M[a, c] * (1.0 if a == c else np.sqrt(2)))
    return np.array(rows)


def solve(R, extra_psd=(), extra_lin=(), obj=None, keep=lambda bl: True, verbose=False, eps=1e-9,
          extra_eq=()):
    """extra_psd: list of (s,s,norb) real symmetric functionals required PSD; extra_lin: list of norb-vectors >= 0;
    extra_eq: list of (vector, value)."""
    nx = R.norb
    rowsA, b, cones = [], [], []
    E = [(R.norm_orb, 1.0)] + [(o, 0.0) for o in R.zero_orbits]
    Aeq = np.zeros((len(E) + len(extra_eq), nx)); beq = np.zeros(len(E) + len(extra_eq))
    for r, (o, v) in enumerate(E):
        Aeq[r, o] = 1; beq[r] = v
    for r, (vec, v) in enumerate(extra_eq):
        Aeq[len(E) + r] = vec; beq[len(E) + r] = v
    rowsA.append(sp.csr_matrix(Aeq)); b.append(beq); cones.append(clarabel.ZeroConeT(len(beq)))
    for bl in R.blocks:
        if not keep(bl):
            continue
        bname, lam, size, pairs, rows = bl
        order = sorted(range(len(pairs)), key=lambda r: (pairs[r][1], pairs[r][0]))
        scale = np.array([1.0 if pairs[r][0] == pairs[r][1] else np.sqrt(2) for r in order])
        rowsA.append(sp.csr_matrix(-(rows[order] * scale[:, None]))); b.append(np.zeros(len(order)))
        cones.append(clarabel.NonnegativeConeT(1) if size == 1 else clarabel.PSDTriangleConeT(size))
    if len(extra_lin):
        L = np.array(extra_lin)
        rowsA.append(sp.csr_matrix(-L)); b.append(np.zeros(len(L))); cones.append(clarabel.NonnegativeConeT(len(L)))
    for M in extra_psd:
        rws = svec_rows(M)
        rowsA.append(sp.csr_matrix(-rws)); b.append(np.zeros(len(rws)))
        cones.append(clarabel.PSDTriangleConeT(M.shape[0]))
    A = sp.vstack(rowsA).tocsc()
    bb = np.concatenate(b)
    q = R.obj.copy() if obj is None else obj
    P = sp.csc_matrix((nx, nx))
    st = clarabel.DefaultSettings()
    st.verbose = verbose
    st.tol_gap_abs = eps; st.tol_gap_rel = eps; st.tol_feas = eps
    st.max_iter = 400
    s = clarabel.DefaultSolver(P, q, A, bb, cones, st)
    sol = s.solve()
    return sol


def cnorm(theta):
    return np.array([np.cos(theta), 1j * np.sin(theta), 0.0])
