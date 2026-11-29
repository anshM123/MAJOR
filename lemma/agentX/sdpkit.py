"""Minimal direct-to-Clarabel LMI builder (no cvxpy canonicalisation).
An expression is a complex vector-valued affine function of a real parameter vector x:
    vec(M) = A @ x + c   (A complex sparse, vec row-major).  Hermitian PSD constraints are realified."""
import numpy as np, scipy.sparse as sp, clarabel

class Prob:
    def __init__(self):
        self.nvar = 0
        self.eqA, self.eqb = [], []
        self.nnA, self.nnb = [], []
        self.psd = []  # (A, b, n)
        self.q = None

    def var_sym(self, n, hermitian=False):
        """returns (start, A_vec) with vec(X) = A_vec @ x."""
        rows, cols, vals = [], [], []
        k = self.nvar
        for i in range(n):
            rows.append(i * n + i); cols.append(k); vals.append(1.0); k += 1
        for i in range(n):
            for j in range(i + 1, n):
                rows += [i * n + j, j * n + i]; cols += [k, k]; vals += [1.0, 1.0]; k += 1
        if hermitian:
            for i in range(n):
                for j in range(i + 1, n):
                    rows += [i * n + j, j * n + i]; cols += [k, k]; vals += [1j, -1j]; k += 1
        start = self.nvar
        self.nvar = k
        return start, (rows, cols, vals, n * n)

    def finalize_var(self, spec):
        rows, cols, vals, nn = spec
        return sp.csr_matrix((np.array(vals, dtype=complex), (rows, cols)), shape=(nn, self.nvar))

    @staticmethod
    def pad(A, nvar):
        A = sp.csr_matrix(A)
        if A.shape[1] < nvar:
            A = sp.hstack([A, sp.csr_matrix((A.shape[0], nvar - A.shape[1]))]).tocsr()
        return A

    def add_eq(self, A, c):
        """A x + c = 0 (complex: real and imag parts)."""
        A = sp.csr_matrix(A); c = np.asarray(c, dtype=complex)
        self.eqA += [A.real if np.iscomplexobj(A) else A, A.imag if np.iscomplexobj(A) else 0 * A]
        self.eqb += [-c.real, -c.imag]

    def add_le(self, A, c):
        """real(A x + c) <= 0"""
        A = sp.csr_matrix(A); c = np.asarray(c, dtype=complex)
        self.nnA.append(sp.csr_matrix(A.real)); self.nnb.append(-c.real)

    def add_psd(self, A, c, n):
        """Hermitian n x n matrix with vec = A x + c must be PSD."""
        A = sp.csr_matrix(A); c = np.asarray(c, dtype=complex)
        Ar, Ai = sp.csr_matrix(A.real), sp.csr_matrix(A.imag)
        cr, ci = c.real, c.imag
        isreal = (Ai.nnz == 0 or abs(Ai).max() < 1e-15) and np.abs(ci).max() < 1e-15
        if isreal:
            self.psd.append((Ar, cr, n))
            return
        # realify [[R, -I],[I, R]] (vec row-major of 2n x 2n)
        idx = np.arange(n * n).reshape(n, n)
        N2 = 2 * n
        rowsR, colsR, rowsI, colsI, sgn = [], [], [], [], []
        for i in range(n):
            for j in range(n):
                k = idx[i, j]
                rowsR += [i * N2 + j, (i + n) * N2 + (j + n)]; colsR += [k, k]
                rowsI += [(i + n) * N2 + j, i * N2 + (j + n)]; colsI += [k, k]; sgn += [1.0, -1.0]
        PR = sp.csr_matrix((np.ones(len(rowsR)), (rowsR, colsR)), shape=(N2 * N2, n * n))
        PI = sp.csr_matrix((np.array(sgn), (rowsI, colsI)), shape=(N2 * N2, n * n))
        self.psd.append((PR @ Ar + PI @ Ai, PR @ cr + PI @ ci, N2))

    def solve(self, q, verbose=False, maxit=200, tol=1e-8):
        nv = self.nvar
        As, bs, cones = [], [], []
        if self.eqA:
            A = sp.vstack([self.pad(a, nv) for a in self.eqA]).tocsr(); b = np.concatenate(self.eqb)
            As.append(A); bs.append(b); cones.append(clarabel.ZeroConeT(A.shape[0]))
        if self.nnA:
            A = sp.vstack([self.pad(a, nv) for a in self.nnA]).tocsr(); b = np.concatenate(self.nnb)
            As.append(A); bs.append(b); cones.append(clarabel.NonnegativeConeT(A.shape[0]))
        for (A, c, n) in self.psd:
            # svec: upper triangle column-wise, offdiag * sqrt2 ; s = b - A_cl x = svec(M)
            ii, jj = [], []
            for j in range(n):
                for i in range(j + 1):
                    ii.append(i); jj.append(j)
            ii = np.array(ii); jj = np.array(jj)
            w = np.where(ii == jj, 1.0, np.sqrt(2) / 2)
            r1 = ii * n + jj; r2 = jj * n + ii
            m = len(ii)
            S = sp.csr_matrix((np.concatenate([w, w]), (np.concatenate([np.arange(m)] * 2), np.concatenate([r1, r2]))), shape=(m, n * n))
            A = self.pad(A, nv)
            As.append(-(S @ A)); bs.append(S @ c); cones.append(clarabel.PSDTriangleConeT(n))
        A = sp.vstack(As).tocsc(); b = np.concatenate(bs)
        P = sp.csc_matrix((nv, nv))
        st = clarabel.DefaultSettings(); st.verbose = verbose; st.max_iter = maxit
        st.tol_gap_abs = tol; st.tol_gap_rel = tol; st.tol_feas = tol
        solver = clarabel.DefaultSolver(P, np.asarray(q, float), A, b, cones, st)
        sol = solver.solve()
        return np.array(sol.x), str(sol.status), sol.obj_val


def kron_right_map(m, B):
    """sparse T with vec(kron(X, B)) = T vec(X), X m x m, B n x n constant (row-major vec)."""
    n = B.shape[0]
    nz = np.argwhere(np.abs(B) > 1e-15)
    rows, cols, vals = [], [], []
    for i in range(m):
        for j in range(m):
            for (k, l) in nz:
                rows.append((i * n + k) * (m * n) + (j * n + l)); cols.append(i * m + j); vals.append(B[k, l])
    return sp.csr_matrix((np.array(vals, dtype=complex), (rows, cols)), shape=((m * n) ** 2, m * m))

def kron_left_map(B, m):
    """vec(kron(B, X)) = T vec(X)."""
    n = B.shape[0]
    nz = np.argwhere(np.abs(B) > 1e-15)
    rows, cols, vals = [], [], []
    for (k, l) in nz:
        for i in range(m):
            for j in range(m):
                rows.append((k * m + i) * (m * n) + (l * m + j)); cols.append(i * m + j); vals.append(B[k, l])
    return sp.csr_matrix((np.array(vals, dtype=complex), (rows, cols)), shape=((m * n) ** 2, m * m))

def congr_map(Lm, Rm):
    """vec(Lm X Rm) = (Lm kron Rm^T) vec(X)  (row-major)."""
    return sp.kron(sp.csr_matrix(Lm), sp.csr_matrix(Rm.T)).tocsr()

def perm_map(P):
    n = len(P)
    return sp.csr_matrix((np.ones(n), (np.arange(n), P)), shape=(n, n))
