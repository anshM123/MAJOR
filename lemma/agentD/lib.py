"""Agent D: pure-state / two-replica objects for the isotropic skew endpoint.

z in (C^3)^{(x)n}, stored as a flat vector of length 3^n (site 0 most significant).
Q(z) = sum_K (-1/2)^{n-|K|} ||Im rho_K||^2  (polynomial form, valid for every z).
"""
import numpy as np
import itertools

d = 3


def rand_z(n, rng):
    return rng.standard_normal(d ** n) + 1j * rng.standard_normal(d ** n)


def isotropize(z):
    """GL(2) on (u, v): make u ⟂ v, |u| = |v|, then |z| = 1, so z^T z = 0."""
    u, v = z.real.copy(), z.imag.copy()
    G = np.array([[u @ u, u @ v], [u @ v, v @ v]])
    w, U = np.linalg.eigh(G)
    Gm = U @ np.diag(w ** -0.5) @ U.T
    u2 = Gm[0, 0] * u + Gm[0, 1] * v
    v2 = Gm[1, 0] * u + Gm[1, 1] * v
    z = u2 + 1j * v2
    return z / np.linalg.norm(z)


def reduced(z, K, n):
    """rho_K = Tr_{K^c} |z><z| as a 3^|K| x 3^|K| matrix."""
    K = list(K)
    Kc = [s for s in range(n) if s not in K]
    T = z.reshape([d] * n)
    T = np.transpose(T, K + Kc).reshape(d ** len(K), d ** len(Kc))
    return T @ T.conj().T


def subsets(n):
    for r in range(n + 1):
        for K in itertools.combinations(range(n), r):
            yield K


def AB(z, n):
    A, B = {}, {}
    for K in subsets(n):
        r = reduced(z, K, n)
        A[K] = np.real(np.trace(r @ r))
        B[K] = np.real(np.trace(r @ r.conj()))
    return A, B


def Q_def(z, n):
    s = 0.0
    for K in subsets(n):
        r = reduced(z, K, n)
        s += (-0.5) ** (n - len(K)) * np.linalg.norm(r.imag) ** 2
    return s


def SA_SB(z, n):
    A, B = AB(z, n)
    SA = sum((-0.5) ** (n - len(K)) * A[K] for K in A)
    SB = sum((-0.5) ** (n - len(K)) * B[K] for K in B)
    return SA, SB


# ---- per-site projections of 3x3 operators onto j0, j1, j2 (real basis) ----
def proj_site(X, n, s, j):
    T = X.reshape([d] * n + [d] * n)
    T = np.moveaxis(T, [s, n + s], [0, 1])
    sh = T.shape
    T = T.reshape(d, d, -1)
    if j == 0:
        out = np.einsum('aak->k', T)[None, None, :] * np.eye(d)[:, :, None] / d
    elif j == 1:
        out = (T - np.transpose(T, (1, 0, 2))) / 2
    else:
        out = (T + np.transpose(T, (1, 0, 2))) / 2 - \
            np.einsum('aak->k', T)[None, None, :] * np.eye(d)[:, :, None] / d
    out = out.reshape(sh)
    out = np.moveaxis(out, [0, 1], [s, n + s])
    return out.reshape(d ** n, d ** n)


def sector_purities(z, n):
    """p_rho = || Pi_rho (|z><z|) ||^2 for rho in {0,1,2}^n."""
    X = np.outer(z, z.conj())
    p = {}
    for rho in itertools.product(range(3), repeat=n):
        Y = X
        for s, j in enumerate(rho):
            Y = proj_site(Y, n, s, j)
        p[rho] = np.linalg.norm(Y) ** 2
    return p


# ---- two-replica local operators on C^3 (x) C^3 (index order rep1, rep2) ----
I9 = np.eye(9)
F9 = np.zeros((9, 9))
for a in range(3):
    for b in range(3):
        F9[3 * b + a, 3 * a + b] = 1
Om = np.eye(3).reshape(9)
D9 = np.outer(Om, Om)
E0 = D9 / 3
E1 = (I9 - F9) / 2
E2 = (I9 + F9) / 2 - D9 / 3


def two_rep_expect(x, y, ops, n):
    """< x (x) y | (x)_s ops[s] | x (x) y >, ops[s] 9x9 acting on (rep1_s, rep2_s)."""
    X = x.reshape([d] * n)
    Y = y.reshape([d] * n)
    psi = np.multiply.outer(X, Y)  # indices a_1..a_n, b_1..b_n
    phi = psi.copy()
    for s in range(n):
        O = ops[s].reshape(3, 3, 3, 3)  # (a',b',a,b)
        phi = np.tensordot(O, phi, axes=([2, 3], [s, n + s]))  # new a',b' in front
        # move them back
        phi = np.moveaxis(phi, [0, 1], [s, n + s])
    return np.vdot(psi, phi)
