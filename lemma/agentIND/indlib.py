"""Agent IND library: q_N on real rank-two operators, the strongly balanced constraint manifold B_N, its KKT data
(Lagrange multipliers), a Riemannian minimiser on B_N, and two-copy contractions.

Conventions (as in support-and-projector-notes and agentZR):
  q_N(t, C) = sum_J (-t)^{|J|} ||Tr_J C||_F^2,  t = 1/2 unless stated.
  A real plane is X = [x y] (D x 2, D = 3^N, orthonormal), P = X X^T.
  Strong balance: Tr_{s^c}(x_i x_j^T) = delta_ij I/3 at every copy s (i, j in {0, 1}).
"""
import itertools
import numpy as np

# ---------------------------------------------------------------- basic tensor helpers

def subsets(N):
    for k in range(N + 1):
        for K in itertools.combinations(range(N), k):
            yield K


def mat(v, N, K):
    """vector v (3^N) as a 3^|K| x 3^(N-|K|) matrix, rows = copies in K (in the given order)."""
    Kc = [s for s in range(N) if s not in K]
    T = v.reshape([3] * N)
    return np.transpose(T, list(K) + Kc).reshape(3 ** len(K), 3 ** len(Kc)), Kc


def unmat(Mx, N, K, Kc):
    T = Mx.reshape([3] * N)
    perm = list(K) + list(Kc)
    return np.transpose(T, np.argsort(perm)).reshape(-1)


# ---------------------------------------------------------------- q on rank <= k operators C = L R^T

def q_LR(L, R, N, t=0.5):
    """q_N(t, C) for C = sum_i L[:, i] R[:, i]^T (real)."""
    k = L.shape[1]
    tot = 0.0
    for K in subsets(N):
        J = N - len(K)
        w = (-t) ** J
        if len(K) == 0:
            tr = sum(L[:, i] @ R[:, i] for i in range(k))
            tot += w * tr * tr
            continue
        Ls = [mat(L[:, i], N, K)[0] for i in range(k)]
        Rs = [mat(R[:, i], N, K)[0] for i in range(k)]
        if len(K) <= J:
            T = sum(Ls[i] @ Rs[i].T for i in range(k))
            tot += w * np.sum(T * T)
        else:
            s = 0.0
            for i in range(k):
                for j in range(k):
                    s += np.sum((Ls[j].T @ Ls[i]) * (Rs[j].T @ Rs[i]))
            tot += w * s
    return tot


def q_psd(A, N, t=0.5):
    return q_LR(A, A, N, t)


def fro2_LR(L, R):
    G1 = L.T @ L
    G2 = R.T @ R
    return float(np.sum(G1 * G2))


# ---------------------------------------------------------------- q on projectors and its gradient

def q_and_phiX(X, N, t=0.5):
    """X orthonormal D x m. Returns q_N(t, P) and Y = Phi_t(P) X with Phi_t = sum_K (-t)^{N-|K|} rho_K (x) I."""
    m = X.shape[1]
    f = 0.0
    Y = np.zeros_like(X)
    for K in subsets(N):
        wK = (-t) ** (N - len(K))
        k = len(K)
        if k == 0:
            f += wK * m * m
            Y += wK * m * X
            continue
        if k == N:
            f += wK * m
            Y += wK * X
            continue
        Ms = []
        for a in range(m):
            Mx, Kc = mat(X[:, a], N, K)
            Ms.append(Mx)
        if k <= N - k:
            rho = sum(Mx @ Mx.T for Mx in Ms)
            f += wK * np.sum(rho * rho)
            for a in range(m):
                Y[:, a] += wK * unmat(rho @ Ms[a], N, K, Kc)
        else:
            G = [[Ms[a].T @ Ms[b] for b in range(m)] for a in range(m)]
            f += wK * sum(np.sum(G[a][b] * G[a][b]) for a in range(m) for b in range(m))
            for c in range(m):
                acc = sum(Ms[a] @ G[a][c] for a in range(m))
                Y[:, c] += wK * unmat(acc, N, K, Kc)
    return f, Y


# ---------------------------------------------------------------- strong balance: constraints, normals, multipliers

E9 = [np.eye(3)[:, [a]] @ np.eye(3)[[b], :] for a in range(3) for b in range(3)]   # elementary 3x3
SYM6 = []
for a in range(3):
    for b in range(a, 3):
        Mx = np.zeros((3, 3)); Mx[a, b] = 1; Mx[b, a] = 1
        SYM6.append(Mx / np.linalg.norm(Mx))


def one_site(X, N, s):
    """returns the list of 3 x 3^(N-1) matricisations at copy s."""
    return [mat(X[:, i], N, (s,))[0] for i in range(X.shape[1])]


def constraints(X, N):
    """vector of constraint values  <E, rho_s^{ij}> - delta_ij Tr(E)/3, ordered as in normals()."""
    vals = []
    for s in range(N):
        Ms = one_site(X, N, s)
        for i in range(2):
            for j in range(i, 2):
                rho = Ms[i] @ Ms[j].T
                basis = SYM6 if i == j else E9
                for E in basis:
                    vals.append(np.sum(E * rho) - (np.trace(E) / 3 if i == j else 0.0))
    return np.array(vals)


def apply_site(E, v, N, s):
    """(E acting on copy s) v."""
    Mx, Kc = mat(v, N, (s,))
    return unmat(E @ Mx, N, (s,), Kc)


def normals(X, N):
    """matrix whose columns are the gradients (flattened D x 2, column-major per X column) of the constraint
    functions f = <E, Tr_{s^c}(x_i x_j^T)> = x_i^T (E (x) I) x_j  (E^T acts on x_i for the x_j-gradient)."""
    D = X.shape[0]
    cols = []
    for s in range(N):
        for i in range(2):
            for j in range(i, 2):
                basis = SYM6 if i == j else E9
                for E in basis:
                    g = np.zeros((D, 2))
                    g[:, i] += apply_site(E, X[:, j], N, s)
                    g[:, j] += apply_site(E.T, X[:, i], N, s)
                    cols.append(g.reshape(-1, order='F'))
    return np.array(cols).T


def strong_defect(X, N):
    """sum_s sum_ij ||rho_s^{ij} - delta_ij I/3||^2 (X orthonormal); zero iff strongly balanced."""
    d = 0.0
    for s in range(N):
        Ms = one_site(X, N, s)
        for i in range(2):
            for j in range(2):
                rho = Ms[i] @ Ms[j].T - (np.eye(3) / 3 if i == j else 0)
                d += np.sum(rho * rho)
    return d


def kkt(X, N, t=0.5):
    """gradient of q (4 Phi(P) X), its tangential part, the multipliers.  Returns q, |grad_tan|, |grad|, lam, Nmat."""
    q, Y = q_and_phiX(X, N, t)
    G = 4 * Y
    Nm = normals(X, N)
    g = G.reshape(-1, order='F')
    lam, *_ = np.linalg.lstsq(Nm, g, rcond=None)
    gt = g - Nm @ lam
    return q, np.linalg.norm(gt), np.linalg.norm(g), lam, Nm, gt.reshape(X.shape, order='F')


def retract(X, N, iters=8, tol=1e-14):
    """Gauss-Newton projection of X onto the constraint set (orthonormality + strong balance)."""
    for _ in range(iters):
        c = constraints(X, N)
        if np.max(np.abs(c)) < tol:
            break
        Nm = normals(X, N)
        dl, *_ = np.linalg.lstsq(Nm.T, c, rcond=None)      # minimal-norm step in span(normals)
        X = X - dl.reshape(X.shape, order='F')
    # final exact orthonormalisation (keeps balance to second order)
    Q, _ = np.linalg.qr(X)
    return Q


def riemannian_min(X, N, t=0.5, iters=500, step=0.05, tolg=1e-9, verbose=False):
    """projected-gradient descent with BB steps and retraction on B_N."""
    X = retract(X, N)
    q, gn, _, _, _, gt = kkt(X, N, t)
    Xold, gold = None, None
    for it in range(iters):
        if Xold is not None:
            sv = (X - Xold).reshape(-1); yv = (gt - gold).reshape(-1)
            den = sv @ yv
            step = abs(sv @ sv / den) if abs(den) > 1e-30 else step
            step = min(step, 1.0)
        # Armijo backtracking
        while True:
            Xn = retract(X - step * gt, N)
            qn, _ = q_and_phiX(Xn, N, t)
            if qn <= q - 1e-4 * step * gn ** 2 or step < 1e-12:
                break
            step *= 0.5
        Xold, gold = X, gt
        X = Xn
        q, gn, _, _, _, gt = kkt(X, N, t)
        if verbose and it % 25 == 0:
            print(f"   it {it}: q = {q:.12f}  |grad_tan| = {gn:.2e}  step {step:.2e}  defect {strong_defect(X, N):.1e}",
                  flush=True)
        if gn < tolg:
            break
    return X, q, gn


# ---------------------------------------------------------------- two-copy contractions

def pair_blocks(X, N, a, b):
    """X_alpha: for each column, the 9 x 3^(N-2) matricisation with the pair (a, b) as rows."""
    return [mat(X[:, i], N, (a, b))[0] for i in range(X.shape[1])]


def contract(Xb, om, omp=None):
    """range vectors <om|x_i> and co-range vectors <omp|x_i>; om, omp unit vectors in R^9."""
    L = np.stack([om @ Mx for Mx in Xb], 1)
    R = L if omp is None else np.stack([omp @ Mx for Mx in Xb], 1)
    return L, R


def proj_of(L):
    Q, _ = np.linalg.qr(L)
    return Q


# ---------------------------------------------------------------- general rank-two PSD C = L L^T: q and Phi(C) L

def q_and_phiL(L, N, t=0.5):
    """L: D x m arbitrary. Returns q_N(t, L L^T) and Y = Phi_t(L L^T) L (Euclidean gradient of q is 4 Y)."""
    m = L.shape[1]
    f = 0.0
    Y = np.zeros_like(L)
    for K in subsets(N):
        wK = (-t) ** (N - len(K))
        k = len(K)
        if k == 0:
            tr = float(np.sum(L * L))
            f += wK * tr * tr
            Y += wK * tr * L
            continue
        if k == N:
            G = L.T @ L
            f += wK * float(np.sum(G * G))
            Y += wK * L @ G
            continue
        Ms = [mat(L[:, a], N, K) for a in range(m)]
        Kc = Ms[0][1]; Ms = [x[0] for x in Ms]
        if k <= N - k:
            rho = sum(Mx @ Mx.T for Mx in Ms)
            f += wK * np.sum(rho * rho)
            for a in range(m):
                Y[:, a] += wK * unmat(rho @ Ms[a], N, K, Kc)
        else:
            G = [[Ms[a].T @ Ms[b] for b in range(m)] for a in range(m)]
            f += wK * sum(np.sum(G[a][b] * G[a][b]) for a in range(m) for b in range(m))
            for c in range(m):
                acc = sum(Ms[a] @ G[a][c] for a in range(m))
                Y[:, c] += wK * unmat(acc, N, K, Kc)
    return f, Y


def riemannian_min_general(fg, X, N, iters=500, tolg=1e-9, verbose=False, step=0.05):
    """minimise f over B_N (orthonormal strongly balanced planes); fg(X) -> (f, Euclidean gradient D x 2)."""
    X = retract(X, N)

    def tangent(X):
        f, G = fg(X)
        Nm = normals(X, N)
        g = G.reshape(-1, order='F')
        lam, *_ = np.linalg.lstsq(Nm, g, rcond=None)
        gt = (g - Nm @ lam).reshape(X.shape, order='F')
        return f, gt
    f, gt = tangent(X); gn = np.linalg.norm(gt)
    Xold = gold = None
    for it in range(iters):
        if Xold is not None:
            sv = (X - Xold).reshape(-1); yv = (gt - gold).reshape(-1); den = sv @ yv
            step = min(abs(sv @ sv / den), 1.0) if abs(den) > 1e-30 else step
        while True:
            Xn = retract(X - step * gt, N)
            fn = fg(Xn)[0]
            if fn <= f - 1e-4 * step * gn ** 2 or step < 1e-12:
                break
            step *= 0.5
        Xold, gold = X, gt
        X = Xn
        f, gt = tangent(X); gn = np.linalg.norm(gt)
        if verbose and it % 50 == 0:
            print(f"     it {it}: f = {f:.10f} |grad_tan| = {gn:.2e}", flush=True)
        if gn < tolg:
            break
    return X, f, gn
