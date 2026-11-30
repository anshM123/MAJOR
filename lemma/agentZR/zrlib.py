"""Agent ZR library: the endpoint form on rank-two projectors, with partial-trace weights.

For a plane V = span(columns of X) in (C^3)^{(x)N} (X is D x 2, D = 3^N) and P = P_V,

    f_w(P) = sum_K w_K ||rho_K||_F^2,   rho_K = Tr_{K^c} P  (K = set of KEPT copies),

and q_N(t, P) is the case w_K = (-t)^{N-|K|}.  The gradient of f_w on the Grassmannian is
4 (I - P) Phi_w(P) X with Phi_w(P) = sum_K w_K rho_K (x) I_{K^c}  (X orthonormal, real or complex;
for complex X the factor is 2 and the gradient is w.r.t. conj(X)).
Everything is computed from reshaped vectors, choosing the cheaper side of each cut.
"""
import itertools
import numpy as np


def subsets(N):
    for k in range(N + 1):
        for K in itertools.combinations(range(N), k):
            yield K


def weights_q(N, t=0.5):
    return {K: (-t) ** (N - len(K)) for K in subsets(N)}


def _mat(x, N, K):
    """vector x (length 3^N) reshaped as a (3^|K|) x (3^{N-|K|}) matrix, K = row copies."""
    Kc = [s for s in range(N) if s not in K]
    T = x.reshape([3] * N)
    return np.transpose(T, list(K) + Kc).reshape(3 ** len(K), 3 ** len(Kc)), Kc


def _unmat(M, N, K, Kc):
    T = M.reshape([3] * N)
    perm = list(K) + Kc
    inv = np.argsort(perm)
    return np.transpose(T, inv).reshape(-1)


def orth(X):
    Q, R = np.linalg.qr(X)
    return Q, R


def fw_and_phi(Xh, N, w):
    """Xh orthonormal D x m.  Returns f_w(P) and Y = Phi_w(P) Xh (D x m), P = Xh Xh^*."""
    m = Xh.shape[1]
    f = 0.0
    Y = np.zeros_like(Xh)
    for K, wK in w.items():
        if wK == 0:
            continue
        k = len(K)
        if k == 0:
            # rho = Tr P = m, Phi term = wK * m * I
            f += wK * m * m
            Y += wK * m * Xh
            continue
        if k == N:
            # rho = P; ||P||^2 = m; Phi term = wK * P, P Xh = Xh
            f += wK * m
            Y += wK * Xh
            continue
        Ms = []
        for a in range(m):
            M, Kc = _mat(Xh[:, a], N, K)
            Ms.append(M)
        if k <= N - k:
            rho = sum(M @ M.conj().T for M in Ms)
            f += wK * np.real(np.vdot(rho, rho))
            for a in range(m):
                Y[:, a] += wK * _unmat(rho @ Ms[a], N, K, Kc)
        else:
            G = [[Ms[a].conj().T @ Ms[b] for b in range(m)] for a in range(m)]  # (Kc x Kc)
            f += wK * sum(np.real(np.vdot(G[a][b], G[a][b])) for a in range(m) for b in range(m))
            for c in range(m):
                acc = sum(Ms[a] @ G[a][c] for a in range(m))
                Y[:, c] += wK * _unmat(acc, N, K, Kc)
    return f, Y


def margs(Xh, N, K):
    """rho_K for P = Xh Xh^* (small K only)."""
    rho = 0
    for a in range(Xh.shape[1]):
        M, _ = _mat(Xh[:, a], N, K)
        rho = rho + M @ M.conj().T
    return rho


def cross_marg(x, y, N, s):
    Mx, _ = _mat(x, N, (s,))
    My, _ = _mat(y, N, (s,))
    return Mx @ My.conj().T


def balance_residuals(Xh, N):
    """weak: max_s ||rho_s - (2/3) I||; strong: B1 = (1/2) sum_s (3||Tr_s P||^2 - 2) (>= 0, = 0 iff strongly balanced)."""
    weak = max(np.abs(margs(Xh, N, (s,)) - (2 / 3) * np.eye(3)).max() for s in range(N))
    strong = 0.0
    for s in range(N):
        K = tuple(r for r in range(N) if r != s)
        if len(K) <= 1:
            rho = margs(Xh, N, K)
            nrm = np.real(np.vdot(rho, rho))
        else:
            Ms = [_mat(Xh[:, a], N, K)[0] for a in range(Xh.shape[1])]
            nrm = sum(np.linalg.norm(Ms[a].conj().T @ Ms[b]) ** 2 for a in range(2) for b in range(2))
        strong += 0.5 * (3 * nrm - 2)
    return weak, strong


def local_min_eigs(Xh, N):
    return [float(np.linalg.eigvalsh(margs(Xh, N, (s,)))[0]) for s in range(N)]


def q_direct(C, N, t=0.5):
    """reference implementation from the definition (small N only)."""
    tot = 0.0
    for K in subsets(N):
        J = [s for s in range(N) if s not in K]
        Xr = C.reshape([3] * 2 * N)
        rem = list(range(N))
        for s in sorted(J, reverse=True):
            i = rem.index(s)
            Xr = np.trace(Xr, axis1=i, axis2=len(rem) + i)
            rem.pop(i)
        tot += (-t) ** len(J) * np.sum(np.abs(Xr) ** 2)
    return tot


def make_objective(N, w):
    """f(X) and Euclidean gradient for unconstrained real X (D x 2), P = X (X^T X)^{-1} X^T."""
    D = 3 ** N

    def fun(xflat):
        X = xflat.reshape(D, 2)
        Xh, R = orth(X)
        f, Y = fw_and_phi(Xh, N, w)
        Gr = 4 * (Y - Xh @ (Xh.T @ Y))
        grad = Gr @ np.linalg.inv(R).T
        return f, grad.reshape(-1)
    return fun
