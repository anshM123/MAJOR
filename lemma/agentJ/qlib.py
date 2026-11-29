"""Mixed local dimensions. Operators as tensors shape dims+dims. Old sites carry the Werner weight
B: X -> X - (1/2) I (x) Tr_s X (valid for any local dim: <X,B^{(x)}X> = sum_K (-1/2)^|K| ||Tr_K X||^2).
The last ('open') site has dim 3 and O(3) channel weights (w0, w1, w2)."""
import numpy as np
from scipy.optimize import minimize


def apply_old(X, N, s, t=0.5):
    Xt = np.moveaxis(X, [s, N + s], [0, 1])
    k = Xt.shape[0]
    tr = np.einsum('aa...->...', Xt)
    Y = Xt - t * np.einsum('ab,...->ab...', np.eye(k), tr)
    return np.moveaxis(Y, [0, 1], [s, N + s])


def apply_open(X, N, s, w):
    Xt = np.moveaxis(X, [s, N + s], [0, 1])
    tr = np.einsum('aa...->...', Xt)
    P0 = np.einsum('ab,...->ab...', np.eye(3), tr) / 3
    P1 = (Xt - np.swapaxes(Xt, 0, 1)) / 2
    P2 = (Xt + np.swapaxes(Xt, 0, 1)) / 2 - P0
    return np.moveaxis(w[0] * P0 + w[1] * P1 + w[2] * P2, [0, 1], [s, N + s])


def form(J, N, w_open, open_sites=None):
    """open_sites: dict site->weights; all other sites Werner B."""
    if open_sites is None:
        open_sites = {N - 1: w_open}
    Y = J
    for s in range(N):
        Y = apply_open(Y, N, s, open_sites[s]) if s in open_sites else apply_old(Y, N, s)
    return np.sum(J * Y)


def minimize_form(dims, open_sites, rng, starts=5, iters=4000, p0=None):
    N = len(dims); m = int(np.prod(dims))

    def f(p):
        x = p[:m].reshape(dims); y = p[m:].reshape(dims)
        J = np.multiply.outer(x, y) - np.multiply.outer(y, x)
        nJ = np.sum(J * J)
        Y = J
        for s in range(N):
            Y = apply_open(Y, N, s, open_sites[s]) if s in open_sites else apply_old(Y, N, s)
        r = np.sum(J * Y) / nJ
        G = (2 * (Y - r * J) / nJ).reshape(m, m)
        return r, np.concatenate([(G - G.T) @ p[m:], (G.T - G) @ p[:m]])
    best = (np.inf, None)
    for s in range(starts):
        q0 = p0 if (p0 is not None and s == 0) else rng.standard_normal(2 * m)
        res = minimize(f, q0, jac=True, method='L-BFGS-B', options={'maxiter': iters, 'gtol': 1e-13, 'ftol': 1e-16})
        if res.fun < best[0]:
            best = (res.fun, res.x)
    return best


def apply_open_G(X, N, s, w0, w2, g):
    """open site: weight w0 on trace, w2 on sym-traceless, diagonal 3x3 G=diag(g) on the eps (vector) channel."""
    Xt = np.moveaxis(X, [s, N + s], [0, 1])
    tr = np.einsum('aa...->...', Xt)
    P0 = np.einsum('ab,...->ab...', np.eye(3), tr) / 3
    P1 = (Xt - np.swapaxes(Xt, 0, 1)) / 2
    P2 = (Xt + np.swapaxes(Xt, 0, 1)) / 2 - P0
    Gm = np.array([[0, g[2], g[1]], [g[2], 0, g[0]], [g[1], g[0], 0]])
    P1 = P1 * Gm.reshape((3, 3) + (1,) * (P1.ndim - 2))
    return np.moveaxis(w0 * P0 + P1 + w2 * P2, [0, 1], [s, N + s])


def minimize_formG(dims, g, rng, starts=4, iters=4000):
    N = len(dims); m = int(np.prod(dims))
    def f(p):
        x = p[:m].reshape(dims); y = p[m:].reshape(dims)
        J = np.multiply.outer(x, y) - np.multiply.outer(y, x)
        nJ = np.sum(J * J)
        Y = J
        for s in range(N - 1):
            Y = apply_old(Y, N, s)
        Y = apply_open_G(Y, N, N - 1, -0.5, 1.0, g)
        r = np.sum(J * Y) / nJ
        G = (2 * (Y - r * J) / nJ).reshape(m, m)
        return r, np.concatenate([(G - G.T) @ p[m:], (G.T - G) @ p[:m]])
    best = (np.inf, None)
    for s in range(starts):
        res = minimize(f, rng.standard_normal(2 * m), jac=True, method='L-BFGS-B', options={'maxiter': iters, 'gtol': 1e-13, 'ftol': 1e-16})
        if res.fun < best[0]: best = (res.fun, res.x)
    return best


def channels(J, N):
    """s = c2 - c0/6, R_cd = q_n(A^c, A^d) (3x3), for J with open last site (old sites Werner)."""
    n = N - 1
    Jt = np.moveaxis(J, [n, 2 * N - 1], [0, 1])  # (a,b, rows(n), cols(n))
    def qn(X, Y):
        Z = Y
        for s_ in range(n):
            Z = apply_old(Z, n, s_)
        return np.sum(X * Z)
    T = np.einsum('aa...->...', Jt)
    S = (Jt + np.swapaxes(Jt, 0, 1)) / 2
    S0 = S - np.einsum('ab,...->ab...', np.eye(3), T) / 3
    A = (Jt - np.swapaxes(Jt, 0, 1)) / 2
    c2 = sum(qn(S0[a, b], S0[a, b]) for a in range(3) for b in range(3))
    c0 = qn(T, T)
    pairs = [(1, 2), (2, 0), (0, 1)]
    Av = [A[a, b] for (a, b) in pairs]
    R = np.array([[qn(Av[c], Av[d]) for d in range(3)] for c in range(3)])
    return c2 - c0 / 6, R
