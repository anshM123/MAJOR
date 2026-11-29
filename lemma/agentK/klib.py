"""Agent K library.  Operators on (C^3)^{(x)n} as (3^n x 3^n) matrices, site 0 most significant.
q_n(C) = <C, B^{(x)n} C>,  B X = X - 1/2 I (x) Tr_s X per site.

Thin-site lemma in 'span form': w = (w0,w1,w2,w3) = (x1,x2,y1,y2) real (or complex) vectors,
C(c) = sum_ij c_ij w_i w_j^T,  q(C(c)) = c^dag Gram c,  Gram_(ij),(kl) = <w_i w_j^T, B w_k w_l^T>.
L_g(J) = 1/4 [ q(J11-J22) + q(J12+J21) + g q(J12-J21) ],  J_ab = w_a w_{b+2}^T - w_{a+2} w_b^T  (a,b in {0,1}).
"""
import numpy as np
from scipy.optimize import minimize


def Bop(X, n, t=0.5, d=3):
    """apply B^{(x)n} to matrix X (d^n x d^n)."""
    sh = (d,) * (2 * n)
    Y = X.reshape(sh)
    for s in range(n):
        Yt = np.moveaxis(Y, [s, n + s], [0, 1])
        tr = np.einsum('aa...->...', Yt)
        Yt = Yt - t * np.einsum('ab,...->ab...', np.eye(d), tr)
        Y = np.moveaxis(Yt, [0, 1], [s, n + s])
    return Y.reshape(d ** n, d ** n)


def q(X, n, Y=None, d=3):
    if Y is None:
        Y = X
    return np.real(np.vdot(X, Bop(Y, n, d=d)))


def E(i, j, k=4):
    M = np.zeros((k, k)); M[i, j] = 1; return M


def Jcoef(a, b):
    return E(a, b + 2) - E(a + 2, b)


def lam_terms():
    """coefficient matrices c1,c2,c3 with L_g = 1/4[q(C(c1)) + q(C(c2)) + g q(C(c3))]."""
    c1 = Jcoef(0, 0) - Jcoef(1, 1)
    c2 = Jcoef(0, 1) + Jcoef(1, 0)
    c3 = Jcoef(0, 1) - Jcoef(1, 0)
    return c1, c2, c3


def Lam(g):
    c1, c2, c3 = lam_terms()
    v = [c.ravel() for c in (c1, c2, c3)]
    return 0.25 * (np.outer(v[0], v[0]) + np.outer(v[1], v[1]) + g * np.outer(v[2], v[2]))


def gram(ws, n, d=3):
    k = len(ws)
    ops = {}
    for i in range(k):
        for j in range(k):
            ops[i, j] = np.outer(ws[i], ws[j])
    Bs = {key: Bop(v, n, d=d) for key, v in ops.items()}
    G = np.zeros((k * k, k * k))
    for (i, j), A in ops.items():
        for (kk, l), BB in Bs.items():
            G[i * k + j, kk * k + l] = np.real(np.vdot(A, BB))
    return G


def Lval(ws, n, g, d=3):
    G = gram(ws, n, d)
    return np.sum(G * Lam(g)), G


def make_obj(n, g, d=3, terms=None):
    """ratio L_g / ||w-norm|| over real w (4 vectors of length d^n), analytic gradient."""
    if terms is None:
        c1, c2, c3 = lam_terms()
        terms = [(0.25, c1), (0.25, c2), (0.25 * g, c3)]
    m = d ** n

    def f(p):
        w = p.reshape(4, m)
        val = 0.0; grad = np.zeros_like(w); nrm = 0.0; gn = np.zeros_like(w)
        for lam, c in terms:
            C = np.einsum('ij,ia,jb->ab', c, w, w)
            BC = Bop(C, n, d=d)
            val += lam * np.sum(C * BC)
            grad += lam * 2 * (np.einsum('mj,ab,jb->ma', c, BC, w) + np.einsum('im,ab,ia->mb', c, BC, w))
            nrm += np.sum(C * C)
            gn += 2 * (np.einsum('mj,ab,jb->ma', c, C, w) + np.einsum('im,ab,ia->mb', c, C, w))
        r = val / nrm
        return r, ((grad - r * gn) / nrm).ravel()
    return f


def minimize_L(n, g, rng, starts=5, d=3, p0=None, iters=5000, terms=None):
    f = make_obj(n, g, d, terms)
    m = d ** n
    best = (np.inf, None)
    for s in range(starts):
        x0 = p0 if (p0 is not None and s == 0) else rng.standard_normal(4 * m)
        r = minimize(f, x0, jac=True, method='L-BFGS-B', options={'maxiter': iters, 'gtol': 1e-13, 'ftol': 1e-16})
        if r.fun < best[0]:
            best = (r.fun, r.x)
    return best


def Bmix(X, dims, t=0.5):
    """B per site for mixed local dims (Werner weight on every site)."""
    n = len(dims)
    Y = X.reshape(tuple(dims) * 2)
    for s in range(n):
        Yt = np.moveaxis(Y, [s, n + s], [0, 1])
        tr = np.einsum('aa...->...', Yt)
        Yt = Yt - t * np.einsum('ab,...->ab...', np.eye(dims[s]), tr)
        Y = np.moveaxis(Yt, [0, 1], [s, n + s])
    m = int(np.prod(dims))
    return Y.reshape(m, m)


def make_obj_mix(dims, g, terms=None):
    if terms is None:
        c1, c2, c3 = lam_terms()
        terms = [(0.25, c1), (0.25, c2), (0.25 * g, c3)]
    m = int(np.prod(dims))

    def f(p):
        w = p.reshape(4, m)
        val = 0.0; grad = np.zeros_like(w); nrm = 0.0; gn = np.zeros_like(w)
        for lam, c in terms:
            C = np.einsum('ij,ia,jb->ab', c, w, w)
            BC = Bmix(C, dims)
            val += lam * np.sum(C * BC)
            grad += lam * 2 * (np.einsum('mj,ab,jb->ma', c, BC, w) + np.einsum('im,ab,ia->mb', c, BC, w))
            nrm += np.sum(C * C)
            gn += 2 * (np.einsum('mj,ab,jb->ma', c, C, w) + np.einsum('im,ab,ia->mb', c, C, w))
        r = val / nrm
        return r, ((grad - r * gn) / nrm).ravel()
    return f


def minimize_mix(dims, g, rng, starts=5, p0=None, iters=5000):
    f = make_obj_mix(dims, g)
    m = int(np.prod(dims))
    best = (np.inf, None)
    for s in range(starts):
        x0 = p0 if (p0 is not None and s == 0) else rng.standard_normal(4 * m)
        r = minimize(f, x0, jac=True, method='L-BFGS-B', options={'maxiter': iters, 'gtol': 1e-13, 'ftol': 1e-16})
        if r.fun < best[0]:
            best = (r.fun, r.x)
    return best


def parts_mix(p, dims):
    """returns (q(a^b)-part, q(S)-part) = (1/4[q(C1)+q(C2)], 1/4 q(C3)) for real params p."""
    m = int(np.prod(dims)); w = p.reshape(4, m)
    c1, c2, c3 = lam_terms()
    vals = []
    for c in (c1, c2, c3):
        C = np.einsum('ij,ia,jb->ab', c, w, w); vals.append(0.25 * np.sum(C * Bmix(C, dims)))
    return vals[0] + vals[1], vals[2]


def dinkel_mix(dims, g0, rng, its=30, starts=4, p0=None, verbose=True):
    """Dinkelbach downward: g <- N/(-S) at minimiser of N + g S."""
    g = g0; cur = p0; hist = []
    for it in range(its):
        v, p = minimize_mix(dims, g, rng, starts=(1 if cur is not None else starts), p0=cur)
        N, S = parts_mix(p, dims)
        if v < -1e-12 and S < 0:
            g = N / (-S); cur = p; hist.append(g)
            if verbose: print(f'   it {it}: g <= {g:.7f}', flush=True)
        else:
            break
    return g, cur
