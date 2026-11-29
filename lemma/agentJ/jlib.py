"""Agent J: small helpers. Operators on (C^3)^{(x)n} are stored as tensors of shape (3,)*2n,
row indices first (site order 0..n-1), then column indices.

q_n(X) = sum_K (-1/2)^{|K|} ||Tr_K X||^2 = <X, B^{(x)n} X>,  B = 1 - (1/2) E,  E X = I (x) Tr X  (per site).
A per-site weight w = (w0, w1, w2) on the (trace, antisymmetric, traceless-symmetric) parts of the site
operator gives the generalised form q^w (w = (-1/2, 1, 1) is B).
"""
import numpy as np
import itertools

d = 3


def site_parts(X, n, s):
    """Split X at site s into trace / antisym / traceless-sym parts (in the row/col pair of site s)."""
    Xt = np.moveaxis(X, [s, n + s], [0, 1])
    tr = np.einsum('aa...->...', Xt)
    P0 = np.einsum('ab,...->ab...', np.eye(d), tr) / d
    P1 = (Xt - np.swapaxes(Xt, 0, 1)) / 2
    P2 = (Xt + np.swapaxes(Xt, 0, 1)) / 2 - P0
    back = lambda P: np.moveaxis(P, [0, 1], [s, n + s])
    return back(P0), back(P1), back(P2)


def apply_w(X, n, ws):
    """Apply per-site weights ws[s] = (w0,w1,w2) to X."""
    Y = X
    for s in range(n):
        P0, P1, P2 = site_parts(Y, n, s)
        w = ws[s]
        Y = w[0] * P0 + w[1] * P1 + w[2] * P2
    return Y


WB = (-0.5, 1.0, 1.0)


def qform(X, n, ws=None, Y=None):
    if ws is None:
        ws = [WB] * n
    if Y is None:
        Y = X
    return np.real(np.vdot(X, apply_w(Y, n, ws)))


def wedge(x, y, n):
    """x ^ y = x y^T - y x^T as a tensor, x,y of shape (3,)*n (real or complex)."""
    return np.multiply.outer(x, y) - np.multiply.outer(y, x)


def outer(x, y):
    return np.multiply.outer(x, np.conj(y))


def randn(n, rng):
    return rng.standard_normal((d,) * n)


def Qdef(z, n):
    """Q_n(z) = sum_K (-1/2)^{n-|K|} ||Im rho_K||^2 (D's definition)."""
    T = z.reshape((d,) * n)
    s = 0.0
    for r in range(n + 1):
        for K in itertools.combinations(range(n), r):
            Kc = [t for t in range(n) if t not in K]
            M = np.transpose(T, list(K) + Kc).reshape(d ** len(K), -1)
            rho = M @ M.conj().T
            s += (-0.5) ** (n - len(K)) * np.linalg.norm(rho.imag) ** 2
    return s


def min_wedge(N, ws, rng, starts=10, iters=3000, x0=None, cplx=False):
    """min of q^{ws}(x^y)/||x^y||^2 over real x,y (L-BFGS with analytic gradient)."""
    from scipy.optimize import minimize
    sh = (d,) * N
    m = d ** N

    def f(p):
        x = p[:m].reshape(sh); y = p[m:].reshape(sh)
        J = wedge(x, y, N)
        nJ = np.sum(J * J)
        MJ = apply_w(J, N, ws)
        val = np.sum(J * MJ)
        r = val / nJ
        G = 2 * (MJ - r * J) / nJ  # gradient wrt J of ratio
        Gm = G.reshape(m, m)
        gx = (Gm - Gm.T) @ p[m:]
        gy = (Gm.T - Gm) @ p[:m]
        return r, np.concatenate([gx, gy])
    best = (np.inf, None)
    for s in range(starts):
        p0 = rng.standard_normal(2 * m) if (x0 is None or s > 0) else x0
        res = minimize(f, p0, jac=True, method='L-BFGS-B', options={'maxiter': iters, 'gtol': 1e-12, 'ftol': 1e-15})
        if res.fun < best[0]:
            best = (res.fun, res.x)
    return best
