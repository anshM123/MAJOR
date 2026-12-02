"""Exact PT evaluator.

PT  <=>  lambda_min(R) <= (3/2) q,  where R = Re(B^dag K B) is the real part of the
symmetric block of K written in the Cartesian (spin-1) basis vec(sigma_j eps)/sqrt2.
(min over logical frames of <tau|K|tau> equals lambda_min(R).)
slack := (3q - 2 lambda_min(R)) / (mu_n N).  PT holds iff slack >= 0.
"""
import numpy as np
s = 0.4; r = 0.6
TAU = [0.02]
MODE = ['slack']   # 'slack' -> (3q-2lmin)/(mu N);  'ratio' -> 1.5 q / lmin  (<1 iff PT fails)
eps = np.array([[0, 1], [-1, 0]], dtype=complex)
sig = [np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], dtype=complex)]
B = np.stack([(m @ eps).reshape(-1) / np.sqrt(2) for m in sig], 1)   # 4x3, index (c,d) -> 2c+d
F = np.zeros((4, 4))
for c in range(2):
    for d in range(2):
        F[2 * c + d, 2 * d + c] = 1
psim = np.array([0, 1, -1, 0]) / np.sqrt(2)


def applyW(Z, n, d):
    """Z: (D,D) two-copy tensor (copy1 index, copy2 index); apply prod_j (I - s Swap_j)."""
    T = Z.reshape([d] * (2 * n))
    for j in range(n):
        T = T - s * np.swapaxes(T, j, n + j)
    return T.reshape(Z.shape)


def Ktilde(X, Y, n, d):
    """K~_{(c,d'),(c',d'')} = <x_c (x) y_d | W | x_c' (x) y_d'> for non-orthonormal X, Y (D x 2)."""
    Zs = [np.outer(X[:, c], Y[:, e]) for c in range(2) for e in range(2)]
    WZ = [applyW(Z, n, d) for Z in Zs]
    Kt = np.array([[np.vdot(Zs[a], WZ[b]) for b in range(4)] for a in range(4)])
    return Kt, WZ


def small(Kt, S, Gy, n, retall=False):
    """loss from small matrices. K = (S^-1/2 (x) S^1/2) Kt (S^-1/2 (x) S^1/2)."""
    Kt = (Kt + Kt.conj().T) / 2; S = (S + S.conj().T) / 2; Gy = (Gy + Gy.conj().T) / 2
    w, v = np.linalg.eigh(S)
    Sm = v @ np.diag(w ** -0.5) @ v.conj().T; Sp = v @ np.diag(w ** 0.5) @ v.conj().T
    M = np.kron(Sm, Sp)
    K = M.conj().T @ Kt @ M
    N = np.trace(S @ Gy).real
    mu = r ** n / 3
    q = np.trace(K @ F).real
    R = (B.conj().T @ K @ B).real
    ev = np.linalg.eigvalsh(R); lmin = ev[0]
    if MODE[0].startswith('soft') and not retall:
        tau = TAU[0] * ev.mean()
        lmin = ev[0] - tau * np.log(np.sum(np.exp(-(ev - ev[0]) / tau)))   # soft-min <= lambda_min
    sl = (3 * q - 2 * lmin) / (mu * N)
    if retall:
        return dict(slack=sl, ratio=lmin / q, q=q / mu / N, lmin=lmin / mu / N, A=(psim @ K @ psim).real / mu / N,
                    T=np.trace(K).real / mu / N, R=R / mu / N, K=K / mu / N, Rev=np.linalg.eigvalsh(R) / mu / N)
    if MODE[0] in ('ratio', 'softratio'):
        return 1.5 * q / lmin
    if False:
        return dict(slack=sl, q=q / mu / N, lmin=lmin / mu / N, A=(psim @ K @ psim).real / mu / N,
                    T=np.trace(K).real / mu / N, R=R / mu / N, K=K / mu / N, Rev=np.linalg.eigvalsh(R) / mu / N)
    return sl


def gamma(f, M, h=1e-6):
    """Hermitian-gradient Gamma with dL = Re Tr(Gamma dM)."""
    G = np.zeros(M.shape, dtype=complex)
    for a in range(M.shape[0]):
        for b in range(M.shape[1]):
            E = np.zeros(M.shape, dtype=complex); E[a, b] = h
            dr = (f(M + E) - f(M - E)) / (2 * h)
            di = (f(M + 1j * E) - f(M - 1j * E)) / (2 * h)
            G[b, a] = dr - 1j * di
    return G


def loss_grad(X, Y, n, d):
    Kt, WZ = Ktilde(X, Y, n, d)
    S = X.conj().T @ X; Gy = Y.conj().T @ Y
    L = small(Kt, S, Gy, n)
    GK = gamma(lambda M: small(M, S, Gy, n), Kt)
    GS = gamma(lambda M: small(Kt, M, Gy, n), S)
    GY = gamma(lambda M: small(Kt, S, M, n), Gy)
    gX = np.zeros_like(X); gY = np.zeros_like(Y)
    # H_a = sum_b Gamma_{ba} W Z_b
    for a in range(4):
        H = sum(GK[b, a] * WZ[b] for b in range(4))
        c, e = divmod(a, 2)
        gX[:, c] += H @ Y[:, e].conj()
        gY[:, e] += H.T @ X[:, c].conj()
    # dL = 2 Re <dx, g>  (K part has both dZ and dZ^dag terms -> factor 2 included below)
    gX = 2 * gX; gY = 2 * gY
    gX += X @ (GS + GS.conj().T)   # Re Tr(GS dS), dS = dX^dag X + X^dag dX
    gY += Y @ (GY + GY.conj().T)
    return L, gX, gY


def info(X, Y, n, d):
    Kt, _ = Ktilde(X, Y, n, d)
    return small(Kt, X.conj().T @ X, Y.conj().T @ Y, n, True)


def fromC(C, n, d):
    Uf, S_, Vh = np.linalg.svd(C)
    return Uf[:, :2], (Vh[:2].conj().T) * S_[:2]
