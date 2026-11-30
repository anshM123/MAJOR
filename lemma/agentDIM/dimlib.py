"""Core tools for agentDIM: q_{n,s}, minimisation over rank-2 C, flag diagnostics.

Convention: q_{n,s}(C) = sum_J (-s)^{|J|} ||Tr_J C||_F^2 = <C, M_s^{(x)n}(C)>, M_s(X) = X - s Tr(X) I.
"""
import numpy as np
from scipy.optimize import minimize

S = 0.4


def apply_M(X, n, s=S, sites=None):
    """Apply M_s on the listed sites (default all) to X (3^n x 3^n)."""
    T = X.reshape([3] * (2 * n))
    for i in (range(n) if sites is None else sites):
        tr = np.trace(T, axis1=i, axis2=n + i)  # removes axes i, n+i
        tr = np.expand_dims(np.expand_dims(tr, i), n + i)
        eye = np.eye(3).reshape([3 if k in (i, n + i) else 1 for k in range(2 * n)])
        T = T - s * tr * eye
    return T.reshape(3 ** n, 3 ** n)


def q(C, n, s=S):
    return float(np.real(np.vdot(C, apply_M(C, n, s))))


def ratio(C, n, s=S):
    return q(C, n, s) / float(np.real(np.vdot(C, C)))


def _unpack(x, D):
    z = x[: 4 * D].reshape(2, D, 2)
    w = x[4 * D:].reshape(2, D, 2)
    return z[0] + 1j * z[1], w[0] + 1j * w[1]


def _pack(G):
    return np.concatenate([G.real.ravel(), G.imag.ravel()])


def minimise(n, s=S, seed=0, iters=3000, real=False):
    D = 3 ** n
    rng = np.random.default_rng(seed)

    def f(x):
        U, V = _unpack(x, D)
        if real:
            U, V = U.real + 0j, V.real + 0j
        C = U @ V.conj().T
        MC = apply_M(C, n, s)
        nn = np.real(np.vdot(C, C))
        qq = np.real(np.vdot(C, MC))
        r = qq / nn
        gU = 2 * (MC @ V - r * C @ V) / nn
        gV = 2 * (MC.conj().T @ U - r * C.conj().T @ U) / nn
        g = np.concatenate([gU.real.ravel(), gV.real.ravel(), gU.imag.ravel(), gV.imag.ravel()])
        # reorder to match packing: [Ure, Uim, Vre, Vim]
        g = np.concatenate([gU.real.ravel(), gU.imag.ravel(), gV.real.ravel(), gV.imag.ravel()])
        if real:
            g = np.concatenate([gU.real.ravel(), 0 * gU.imag.ravel(), gV.real.ravel(), 0 * gV.imag.ravel()])
        return r, g

    x0 = rng.standard_normal(8 * D)
    res = minimize(f, x0, jac=True, method="L-BFGS-B", options={"maxiter": iters, "gtol": 1e-10})
    U, V = _unpack(res.x, D)
    if real:
        U, V = U.real + 0j, V.real + 0j
    C = U @ V.conj().T
    return C / np.linalg.norm(C), res.fun


def range_proj(C, tol=1e-9):
    u, sv, vh = np.linalg.svd(C)
    r = int((sv > tol * sv[0]).sum())
    return u[:, :r], sv[:r], vh[:r].conj().T


def marginal(P_vecs, n, F):
    """Marginal on sites F of the projector onto span(P_vecs) (columns orthonormal)."""
    r = P_vecs.shape[1]
    T = P_vecs.reshape([3] * n + [r])
    R = [i for i in range(n) if i not in F]
    T = np.transpose(T, list(F) + R + [n]).reshape(3 ** len(F), -1)
    return T @ T.conj().T


def click_law(C, n, s=S):
    """Pr(K=k) for vec C/||C|| under per-site {P_Omega, Q}: from ||Tr_J C||^2 via inclusion-exclusion."""
    import itertools
    nn = np.real(np.vdot(C, C))
    # a_J = Pr(all of J click) = 3^{-|J|} ||Tr_J C||^2/||C||^2
    a = {}
    for k in range(n + 1):
        for J in itertools.combinations(range(n), k):
            X = C.reshape([3] * (2 * n))
            # partial trace over J
            idx = list(range(2 * n))
            Y = X
            m = n
            Jl = sorted(J, reverse=True)
            for i in Jl:
                Y = np.trace(Y, axis1=i, axis2=m + i)
                m -= 1
            a[J] = np.real(np.vdot(Y, Y)) / nn / 3 ** k
    # Pr(exactly set T clicks) = sum_{J ⊇ T} (-1)^{|J|-|T|} a_J
    pk = np.zeros(n + 1)
    for T in a:
        val = 0.0
        for J in a:
            if set(T) <= set(J):
                val += (-1) ** (len(J) - len(T)) * a[J]
        pk[len(T)] += val
    return pk
