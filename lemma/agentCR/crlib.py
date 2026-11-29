"""Agent CR: the cross ratio of whole-problem-routes/README.md Section 1, for an arbitrary vector z.

For a unit z in (C^3)^{(x)n}:
    Delta(z) = 4 q_n(z z^*)                 = 4 sum_J (-1/2)^{|J|} ||Tr_J zz^*||^2
    eps(z)   = 4 b_n(z z^*, zbar z^T)       = 4 sum_J (-1/2)^{|J|} <Tr_J zz^*, Tr_J zbar z^T>
             = 4 sum_J (-1/2)^{|J|} sum_{ab} (Tr_J zz^*)_{ab}^2       (real)
    r(z)     = eps / Delta.
With Z_J the reshaping of z with rows J^c and columns J: Tr_J zz^* = Z Z^*, and
<Tr_J zz^*, conj(Tr_J zz^*)> = ||Z^T Z||^2.  Equivalently Delta = 4<zz|A^{(x)n}|zz>, eps = 4<zz|B^{(x)n}|zz> with
A = I - F/2, B = Omega - I/2 on two replicas (OBSTRUCTIONS.md, 'Sums of squares in x = u + iv').
For real orthonormal (u, v) and z = (u + iv)/sqrt2 these are the Delta_n, eps_n of Section 1.
"""
import itertools
import numpy as np

d = 3


def subsets(n):
    for k in range(n + 1):
        for J in itertools.combinations(range(n), k):
            yield J


class Forms:
    """Delta/4 and eps/4 with gradients (df = Re<G, dz>), cached permutations for fixed n."""

    def __init__(self, n):
        self.n = n
        self.items = []
        for J in subsets(n):
            Jc = [s for s in range(n) if s not in J]
            perm = Jc + list(J)
            inv = np.argsort(perm)
            self.items.append((len(J), perm, inv, d ** len(Jc), d ** len(J)))

    def values(self, z, grad=False):
        n = self.n
        T = z.reshape([d] * n)
        fa = 0.0
        fb = 0.0
        ga = np.zeros(z.shape, complex) if grad else None
        gb = np.zeros(z.shape, complex) if grad else None
        for (j, perm, inv, rows, cols) in self.items:
            c = (-0.5) ** j
            Z = np.transpose(T, perm).reshape(rows, cols)
            if cols <= rows:
                K = Z.conj().T @ Z          # J x J, ||K|| = ||Z Z^*||
                M = Z.T @ Z                 # J x J, complex symmetric
                fa += c * np.vdot(K, K).real
                fb += c * np.vdot(M, M).real
                if grad:
                    GA = 4 * (Z @ K)
                    GB = 4 * (Z.conj() @ M)
            else:
                W = Z @ Z.conj().T          # J^c x J^c Hermitian
                fa += c * np.vdot(W, W).real
                fb += c * np.sum(W * W).real
                if grad:
                    GA = 4 * (W @ Z)
                    GB = 4 * (W.conj() @ Z)
            if grad:
                ga += c * np.transpose(GA.reshape([d] * n), inv).reshape(-1)
                gb += c * np.transpose(GB.reshape([d] * n), inv).reshape(-1)
        if grad:
            return fa, fb, ga, gb
        return fa, fb

    def ratio(self, z):
        fa, fb = self.values(z)
        return fb / fa


# ---------------------------------------------------------------- direct definitions (for checks only)
def ptrace(X, n, J):
    T = X.reshape([d] * (2 * n))
    L = 'abcdefghijklmnopqrstuvwxyz'
    rows = [L[i] for i in range(n)]
    cols = [L[i] if i in J else L[n + i] for i in range(n)]
    keep = [i for i in range(n) if i not in J]
    out = ''.join(rows[i] for i in keep) + ''.join(cols[i] for i in keep)
    m = d ** len(keep)
    return np.einsum(''.join(rows) + ''.join(cols) + '->' + out, T).reshape(m, m)


def bform(X, Y, n, t=0.5):
    return sum((-t) ** len(J) * np.vdot(ptrace(X, n, J), ptrace(Y, n, J)) for J in subsets(n))


def qform(X, n, t=0.5):
    return bform(X, X, n, t).real


# ---------------------------------------------------------------- two-replica operators
def two_replica_ops():
    F = np.zeros((9, 9))
    for i in range(3):
        for j in range(3):
            F[3 * i + j, 3 * j + i] = 1
    Om = np.zeros(9)
    for i in range(3):
        Om[4 * i] = 1
    A = np.eye(9) - F / 2
    B = np.outer(Om, Om) - np.eye(9) / 2
    return A, B


# ---------------------------------------------------------------- translation-invariant MPS
def transfer(As, M):
    """E_M = sum M_{(i i'),(j j')} conj(A_i) (x) conj(A_i') (x) A_j (x) A_j'  (D^4 x D^4).

    For z_n(i_1..i_n) = Tr(A_{i_1} ... A_{i_n}), <z_n z_n| M^{(x)n} |z_n z_n> = Tr(E_M^n)."""
    D = As.shape[1]
    Ac = As.conj()
    # pair tensors: conj side P[(ii')] = Ac_i (x) Ac_i', ket side Q[(jj')] = A_j (x) A_j'
    P = np.einsum('iab,jcd->ijacbd', Ac, Ac).reshape(9, D * D, D * D)
    Q = np.einsum('iab,jcd->ijacbd', As, As).reshape(9, D * D, D * D)
    MQ = np.tensordot(M, Q, axes=([1], [0]))            # (9, D^2, D^2): sum_jj' M_{p,jj'} Q_jj'
    E = np.einsum('pab,pcd->acbd', P, MQ).reshape(D ** 4, D ** 4)
    return E


def mps_vector(As, n):
    D = As.shape[1]
    T = np.zeros((3 ** n, D, D), complex)
    T[:3] = As
    cur = As.copy()
    for _ in range(n - 1):
        cur = np.einsum('xab,ibc->xiac', cur, As).reshape(-1, D, D)
    return np.einsum('xaa->x', cur)
