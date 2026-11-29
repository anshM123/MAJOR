"""Agent V library: q_k(t,C) = <vec C|(I - t Phi)^{(x)k}|vec C>, r(C), adapted and optimised compressions.
C is an N x N complex matrix, N = 3^k (d general).  Copy i acts on row index a_i and column index b_i."""
import numpy as np
from scipy.optimize import minimize

def Wapply(C, k, d=3, t=0.5):
    """matrix of (I - t Phi)^{(x)k} vec C : per copy, subtract t * delta_{a_i b_i} * Tr_i."""
    T = C.reshape((d,) * (2 * k)).copy()
    I = np.eye(d)
    for i in range(k):
        tr = np.trace(T, axis1=i, axis2=k + i)            # axes removed
        # re-insert delta on (i, k+i)
        tr = np.expand_dims(np.expand_dims(tr, i), k + i)  # shape with 1s
        sh = [1] * (2 * k); sh[i] = d; sh[k + i] = d
        T = T - t * tr * I.reshape(sh)
    return T.reshape(d ** k, d ** k)

def q(C, k, d=3, t=0.5):
    return np.vdot(C, Wapply(C, k, d, t)).real

def r(C, k, d=3, t=0.5):
    return q(C, k, d, t) / np.vdot(C, C).real

def red(P, i, k, d=3):
    """copy-i reduced operator of an operator P on (C^d)^k."""
    A = d ** i; B = d ** (k - 1 - i)
    return np.einsum('xiyxjy->ij', P.reshape(A, d, B, A, d, B))

def ranges(C, rank=2):
    U, s, Vh = np.linalg.svd(C)
    return U[:, :rank], Vh[:rank].conj().T

def local_spectra(C, k, d=3, rank=2):
    """eigenvalues (descending) of copy-i reduced range / co-range projectors; trace = rank."""
    U, V = ranges(C, rank)
    out = []
    for i in range(k):
        wL = np.linalg.eigvalsh(red(U @ U.conj().T, i, k, d))[::-1]
        wR = np.linalg.eigvalsh(red(V @ V.conj().T, i, k, d))[::-1]
        out.append((wL, wR))
    return out

def emb(M, i, k, d=3):
    """M on copy i, identity elsewhere."""
    return np.kron(np.kron(np.eye(d ** i), M), np.eye(d ** (k - 1 - i)))

def apply_copy(M, C, i, k, d=3, side='L'):
    """(M_i (x) I) C  (side L)  or  C (M_i (x) I)  (side R), without forming the big kron."""
    A = d ** i; B = d ** (k - 1 - i); N = d ** k
    if side == 'L':
        T = C.reshape(A, d, B, N)
        return np.einsum('ab,xbyz->xayz', M, T).reshape(N, N)
    T = C.reshape(N, A, d, B)
    return np.einsum('zxay,ab->zxby', T, M).reshape(N, N)

def compress(C, P, Q, i, k, d=3):
    return apply_copy(Q, apply_copy(P, C, i, k, d, 'L'), i, k, d, 'R')

def adapted_PQ(C, i, k, d=3, keep=2, rank=2):
    U, V = ranges(C, rank)
    wL, vL = np.linalg.eigh(red(U @ U.conj().T, i, k, d))
    wR, vR = np.linalg.eigh(red(V @ V.conj().T, i, k, d))
    P = vL[:, -keep:] @ vL[:, -keep:].conj().T
    Q = vR[:, -keep:] @ vR[:, -keep:].conj().T
    return P, Q

def adapted_r(C, k, d=3, t=0.5):
    """list over copies of r(adapted compression at copy i)."""
    out = []
    for i in range(k):
        P, Q = adapted_PQ(C, i, k, d)
        Cc = compress(C, P, Q, i, k, d)
        out.append(r(Cc, k, d, t))
    return out

def perp(n):
    n = n / np.linalg.norm(n)
    return np.eye(len(n)) - np.outer(n, n.conj())

def best_comp_copy(C, i, k, d=3, t=0.5, nstart=3, rng=None, pqeq=False, x0s=None):
    """min over rank-(d-1) P, Q at copy i of r(P C Q).  d=3: P = I - n n^*."""
    rng = rng if rng is not None else np.random.default_rng(0)
    nC = np.vdot(C, C).real
    def unpack(x):
        nP = x[0:3] + 1j * x[3:6]
        nQ = nP if pqeq else x[6:9] + 1j * x[9:12]
        return perp(nP), perp(nQ)
    def f(x):
        P, Q = unpack(x)
        Cc = compress(C, P, Q, i, k, d)
        n2 = np.vdot(Cc, Cc).real
        if n2 < 1e-10 * nC:
            return 10.0
        return q(Cc, k, d, t) / n2
    U, V = ranges(C)
    wL, vL = np.linalg.eigh(red(U @ U.conj().T, i, k, d))
    wR, vR = np.linalg.eigh(red(V @ V.conj().T, i, k, d))
    starts = [np.concatenate([vL[:, 0].real, vL[:, 0].imag] + ([] if pqeq else [vR[:, 0].real, vR[:, 0].imag]))]
    if x0s is not None:
        starts += list(x0s)
    dim = 6 if pqeq else 12
    for _ in range(nstart):
        starts.append(rng.standard_normal(dim))
    best = (np.inf, None)
    for x0 in starts:
        res = minimize(f, x0, method='BFGS', options={'gtol': 1e-12, 'maxiter': 400})
        if res.fun < best[0]:
            best = (res.fun, res.x)
    return best[0], unpack(best[1])

# ---------- rank-2 parametrisation and minimisation of r ----------
def unpackUV(x, N):
    z = x[:4 * N] + 1j * x[4 * N:]
    return z[:2 * N].reshape(N, 2), z[2 * N:].reshape(N, 2)

def packUV(U, V):
    z = np.concatenate([U.ravel(), V.ravel()])
    return np.concatenate([z.real, z.imag])

def rgrad_UV(x, k, d=3, t=0.5):
    N = d ** k
    U, V = unpackUV(x, N)
    C = U @ V.conj().T
    G = Wapply(C, k, d, t); n2 = np.vdot(C, C).real
    rv = np.vdot(C, G).real / n2
    H = (G - rv * C) / n2
    gU = 2 * H @ V; gV = 2 * H.conj().T @ U
    g = np.concatenate([gU.ravel(), gV.ravel()])
    return rv, np.concatenate([g.real, g.imag])

def minimise_r(k, d=3, t=0.5, x0=None, rng=None, iters=5000):
    rng = rng if rng is not None else np.random.default_rng()
    N = d ** k
    if x0 is None:
        x0 = rng.standard_normal(8 * N)
    res = minimize(rgrad_UV, x0, args=(k, d, t), jac=True, method='L-BFGS-B',
                   options={'maxiter': iters, 'gtol': 1e-14, 'ftol': 1e-16})
    U, V = unpackUV(res.x, N)
    C = U @ V.conj().T
    return res.fun, C / np.linalg.norm(C), res.x

def rand_rank2(N, rng):
    F = rng.standard_normal((N, 2)) + 1j * rng.standard_normal((N, 2))
    A = rng.standard_normal((N, 2)) + 1j * rng.standard_normal((N, 2))
    return F @ A.conj().T

def qslow(C, k, d=3, t=0.5):
    import itertools
    T = C.reshape((d,) * (2 * k)); tot = 0.0
    for m in range(k + 1):
        for J in itertools.combinations(range(k), m):
            X = T
            # trace copies in J (descending order to keep axis indexing simple)
            kk = k
            for s in sorted(J, reverse=True):
                X = np.trace(X, axis1=s, axis2=kk + s); kk -= 1
            tot += (-t) ** m * np.vdot(X, X).real
    return tot
