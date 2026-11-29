"""Direct Clarabel formulation of Xiong's fixed-W strong-completion SDP (Thm 2.3) for REAL anchors.
Variables: B (real symmetric N^2 x N^2, valid by complex-conjugation averaging since W and a are real) and t.
   maximize t  s.t.  B (a (x) H) = 0,  B - t P_perp >= 0,  2W - B - t I >= 0,  (W - B)^tau >= 0.
t* >= 0  <=> strong completion at a (Xiong Def 2.2(b), Thm 2.3).  mode='ordinary' drops 2W - B >= 0.
Also optionally imposes a symmetry group given by permutation(+sign) matrices of the N^2 space.
"""
import numpy as np, scipy.sparse as sp, clarabel
from ycore import *

def svec_index(n):
    # clarabel: upper triangle, column-major
    I, J = [], []
    for j in range(n):
        for i in range(j+1):
            I.append(i); J.append(j)
    return np.array(I), np.array(J)

def full_to_svec_op(n):
    """sparse matrix S with svec(M) = S @ vec(M) (vec row-major, M symmetric)."""
    I, J = svec_index(n)
    rows = np.arange(len(I))
    sc = np.where(I == J, 1.0, np.sqrt(2)/2)    # sqrt2 * (M_ij + M_ji)/2
    r = np.concatenate([rows, rows]); c = np.concatenate([I*n+J, J*n+I])
    v = np.concatenate([sc, sc])
    v[len(I):][I == J] = 0.0
    return sp.csr_matrix((v, (r, c)), shape=(len(I), n*n))

def svec_to_full_op(n):
    """vec(M) = T @ x where x = svec-like free coords (M_ij for i<=j, unscaled)."""
    I, J = svec_index(n)
    k = np.arange(len(I))
    r = np.concatenate([I*n+J, (J*n+I)[I != J]]); c = np.concatenate([k, k[I != J]])
    return sp.csr_matrix((np.ones(len(r)), (r, c)), shape=(n*n, len(I)))

def pt_perm(N):
    n = N*N
    idx = np.arange(n*n).reshape(N, N, N, N).transpose(2, 1, 0, 3).reshape(-1)
    # (pt X) vec = X vec[idx]
    return sp.csr_matrix((np.ones(n*n), (np.arange(n*n), idx)), shape=(n*n, n*n))

def solve_real(S, a, mode='strong', verbose=False, tcap=1.0):
    N = S.N; n = N*N
    a = np.real(np.asarray(a)); a = a/np.linalg.norm(a)
    T = svec_to_full_op(n); Sv = full_to_svec_op(n); Pt = pt_perm(N)
    nb = T.shape[1]
    W = np.real(S.W); Hm = np.real(S.H)
    Pperp = np.eye(n) - np.kron(np.outer(a, a), np.eye(N))
    # variables x = [b (nb), t]
    blocksA, blocksb, cones = [], [], []
    # equality: B (a (x) e_y) = 0  -> rows r, col (i,y): sum_i a_i B[r,(i,y)]
    Ka = np.kron(a.reshape(N, 1), np.eye(N))          # n x N
    # vec(B Ka) = (I (x) Ka^T) vec(B) (row-major)
    E = sp.kron(sp.eye(n), sp.csr_matrix(Ka.T)) @ T  # (n*N) x nb
    E = E.tocsr(); E.eliminate_zeros()
    # drop redundant rows by keeping only rows r in a^perp (x) H? keep all; Clarabel handles redundancy ok
    blocksA.append(sp.hstack([E, sp.csr_matrix((E.shape[0], 1))])); blocksb.append(np.zeros(E.shape[0]))
    cones.append(clarabel.ZeroConeT(E.shape[0]))
    m = Sv.shape[0]
    # s = b - A x ; cone1: B - t Pperp  => s = svec(B) - t svec(Pperp) => A = [-Sv T, svec(Pperp)], b=0
    A1 = sp.hstack([-(Sv @ T), sp.csr_matrix(Sv @ Pperp.reshape(-1, 1))])
    blocksA.append(A1); blocksb.append(np.zeros(m)); cones.append(clarabel.PSDTriangleConeT(n))
    if mode == 'strong':
        A2 = sp.hstack([Sv @ T, sp.csr_matrix(Sv @ np.eye(n).reshape(-1, 1))])
        blocksA.append(A2); blocksb.append(Sv @ (2*W).reshape(-1)); cones.append(clarabel.PSDTriangleConeT(n))
    # (W - B)^tau = H - pt(B)
    A3 = sp.hstack([Sv @ Pt @ T, sp.csr_matrix((m, 1))])
    blocksA.append(A3); blocksb.append(Sv @ Hm.reshape(-1)); cones.append(clarabel.PSDTriangleConeT(n))
    # t <= tcap
    A4 = sp.csr_matrix(([1.0], ([0], [nb])), shape=(1, nb+1))
    blocksA.append(A4); blocksb.append(np.array([tcap])); cones.append(clarabel.NonnegativeConeT(1))
    A = sp.vstack(blocksA).tocsc(); b = np.concatenate(blocksb)
    q = np.zeros(nb+1); q[-1] = -1.0
    P = sp.csc_matrix((nb+1, nb+1))
    st = clarabel.DefaultSettings(); st.verbose = verbose
    st.max_iter = 200
    solver = clarabel.DefaultSolver(P, q, A, b, cones, st)
    sol = solver.solve()
    x = np.array(sol.x)
    B = (T @ x[:nb]).reshape(n, n)
    return x[-1], B, str(sol.status)

def check_B(S, a, B):
    """independent numpy check of Xiong (2.11) for a given B."""
    N = S.N; n = N*N
    a = np.asarray(a, complex); a = a/np.linalg.norm(a)
    Vp = np.linalg.svd(a.reshape(N, 1))[0][:, 1:]
    P = np.kron(Vp, np.eye(N))
    up = np.linalg.eigvalsh(P.conj().T @ B @ P)[0]
    lo = np.linalg.eigvalsh(2*S.W - B)[0]
    cp_ = np.linalg.eigvalsh(pt(S.W - B, N))[0]
    ker = np.abs(B @ np.kron(a.reshape(N, 1), np.eye(N))).max()
    return up, lo, cp_, ker
