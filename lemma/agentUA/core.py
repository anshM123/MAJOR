"""agentUA core: anchor spectra T_v = R^{-1/2} M_v^Gamma R^{-1/2}, conventions of agentSTRAT/sd2.py.

Vectors of ran (x) co are matrices X[r, c] (r = ran string, c = co string), each of shape (3,)*n.
One doubled site: W = I - s|Omega><Omega|  <->  X -> X - s Tr_site(X) I_site ;  R = W^Gamma = I - sF <-> X -> X - s X^T(site).
K[r,c,a] = (W^{(x)n}(v (x) e_a))[r,c];  G = <v|W|v> (on co);  N = K G^{-1}.
M_v = K G^{-1} K^dag ; Gamma = partial transpose on co:  (M^Gamma X)[i,l] = sum_{j,m,q} N[i,m,q] conj(K[j,l,q]) X[j,m].
"""
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh


def site_ops(s, d=3):
    Om = np.eye(d).ravel()
    W = np.eye(d * d) - s * np.outer(Om, Om)
    F = np.zeros((d * d, d * d))
    for i in range(d):
        for j in range(d):
            F[i * d + j, j * d + i] = 1
    R = np.eye(d * d) - s * F
    a = 0.5 * (1 / np.sqrt(1 - s) + 1 / np.sqrt(1 + s))
    b = 0.5 * (1 / np.sqrt(1 - s) - 1 / np.sqrt(1 + s))
    Rmh = a * np.eye(d * d) + b * F          # (I - sF)^{-1/2}
    Rh = 0.5 * (np.sqrt(1 - s) + np.sqrt(1 + s)) * np.eye(d * d) + 0.5 * (np.sqrt(1 - s) - np.sqrt(1 + s)) * F
    return W, R, Rmh, Rh


def apply_local(T, m9, n, extra=0):
    """apply the d^2 x d^2 site operator m9 (index (r,c),(r',c')) on every site; T shape (d,)*2n + extra axes."""
    d = int(round(np.sqrt(m9.shape[0])))
    m = m9.reshape(d, d, d, d)
    for t in range(n):
        T = np.tensordot(m, T, axes=([2, 3], [t, n + t]))
        T = np.moveaxis(T, [0, 1], [t, n + t])
    return T


class Anchor:
    def __init__(self, v, s, d=3):
        v = np.asarray(v)
        D = v.size
        n = int(round(np.log(D) / np.log(d)))
        assert d ** n == D
        self.d = d
        self.n, self.N, self.s = n, D, s
        self.dt = complex if np.iscomplexobj(v) else float
        v = (v / np.linalg.norm(v)).astype(self.dt)
        self.v = v
        W, R, Rmh, Rh = site_ops(s, d)
        self.W9, self.R9, self.Rmh9, self.Rh9 = W, R, Rmh, Rh
        N = D
        Z = np.zeros((N, N, N), self.dt)
        idx = np.arange(N)
        Z[:, idx, idx] = v[:, None]
        K = apply_local(Z.reshape((d,) * (2 * n) + (N,)), W, n).reshape(N, N, N)
        del Z
        G = np.einsum('r,rab->ab', v.conj(), K)
        G = 0.5 * (G + G.conj().T)
        self.G = G
        self.Gmin = np.linalg.eigvalsh(G).min()
        Ginv = np.linalg.inv(G)
        self.K = K
        self.Kc = K.conj()
        self.Nm = np.tensordot(K, Ginv, axes=([2], [0]))  # N[i,m,q]

    # --- operators on flat vectors of length N^2 ---
    def MG(self, x):
        N = self.N
        X = x.reshape(N, N)
        Z = np.tensordot(self.Kc, X, axes=([0], [0]))       # (l,q,m)
        Y = np.tensordot(self.Nm, Z, axes=([1, 2], [2, 1]))  # (i,l)
        return Y.reshape(-1)

    def loc(self, x, m9):
        n = self.n
        return apply_local(x.reshape((self.d,) * (2 * n)), m9, n).reshape(-1)

    def T(self, x):
        y = self.loc(x, self.Rmh9)
        y = self.MG(y.astype(np.result_type(y, self.dt)))
        return self.loc(y, self.Rmh9)

    def kernel_basis(self):
        """orthonormal basis of R^{1/2}(v (x) co): the forced eigenvalue-1 eigenspace of T."""
        N = self.N
        B = np.zeros((N, N, N), self.dt)
        idx = np.arange(N)
        B[:, idx, idx] = self.v[:, None]
        B = apply_local(B.reshape((self.d,) * (2 * self.n) + (N,)), self.Rh9, self.n).reshape(N * N, N)
        Q, _ = np.linalg.qr(B)
        return Q

    def spectrum(self, k=2, tol=1e-8, deflate=True, which_list=('LA', 'SA'), ncv=None):
        """extremal eigenvalues of T (top one on the complement of the forced eigenvalue-1 eigenspace)."""
        N2 = self.N ** 2
        Q = self.kernel_basis() if deflate else None
        out = {}
        for which in which_list:
            if which == 'LA' and deflate:
                def mv(x, Q=Q):
                    x = np.asarray(x).reshape(-1)
                    x = x - Q @ (Q.conj().T @ x)
                    y = self.T(x)
                    y = y - Q @ (Q.conj().T @ y)
                    return y - 5.0 * (Q @ (Q.conj().T @ np.asarray(x)))
            else:
                def mv(x):
                    return self.T(np.asarray(x).reshape(-1))
            op = LinearOperator((N2, N2), matvec=mv, dtype=self.dt)
            vals = eigsh(op, k=k, which=which, tol=tol, ncv=ncv, maxiter=50000, return_eigenvectors=False)
            out[which] = np.sort(vals)
        return out


def dense_T(v, s, d=3):
    """dense T (n<=4) as a matrix in grouped (r,c) ordering."""
    A = Anchor(v, s, d)
    N2 = A.N ** 2
    T = np.zeros((N2, N2), A.dt)
    for j in range(N2):
        e = np.zeros(N2, A.dt); e[j] = 1
        T[:, j] = A.T(e)
    return 0.5 * (T + T.conj().T), A


# ------------- vector families -------------
def strings(n, d=3):
    return np.array(np.unravel_index(np.arange(d ** n), (d,) * n)).T


def dicke(n, k, letter=1, d=3):
    S = strings(n, d)
    v = ((S == letter).sum(1) == k) & ((S == 0).sum(1) == n - k)
    return v.astype(float)


def wstate(n, d=3):
    return dicke(n, 1, d=d)


def ghz(n):
    S = strings(n)
    return (np.all(S == S[:, :1], axis=1)).astype(float)
