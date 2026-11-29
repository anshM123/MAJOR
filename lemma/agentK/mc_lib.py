"""General complex rank-2 C = U V^dag on (C^d)^{(x)k}; q_k(t,C) = sum_J (-t)^|J| ||Tr_J C||^2."""
import numpy as np
from scipy.optimize import minimize
import klib
def qt(C, dims, t):
    return np.real(np.vdot(C, klib.Bmix(C, dims, t=t)))
def make(dims, t):
    m = int(np.prod(dims))
    def unpack(p):
        U = (p[:2*m] + 1j*p[2*m:4*m]).reshape(m, 2); V = (p[4*m:6*m] + 1j*p[6*m:]).reshape(m, 2)
        return U, V
    def f(p):
        U, V = unpack(p); C = U @ V.conj().T
        G = klib.Bmix(C, dims, t=t); val = np.real(np.vdot(C, G)); nr = np.real(np.vdot(C, C))
        r = val / nr
        H = G - r * C
        gU = 2 * H @ V / nr; gV = 2 * H.conj().T @ U / nr
        return r, np.concatenate([gU.real.ravel(), gU.imag.ravel(), gV.real.ravel(), gV.imag.ravel()])
    return f, unpack
def minimise(dims, t, rng, starts=5, p0=None, iters=6000):
    f, unpack = make(dims, t); m = int(np.prod(dims))
    best = (np.inf, None)
    res = []
    for s in range(starts):
        x0 = p0 if (p0 is not None and s == 0) else rng.standard_normal(8 * m)
        r = minimize(f, x0, jac=True, method='L-BFGS-B', options={'maxiter': iters, 'gtol': 1e-12, 'ftol': 1e-15})
        res.append((r.fun, r.x))
        if r.fun < best[0]: best = (r.fun, r.x)
    return best, res, unpack
def local_spectra(C, dims):
    """eigenvalues of reduced operators (per copy) of the projectors onto ran C and ran C^*, normalised trace 2."""
    U, s, Vh = np.linalg.svd(C); r = int(np.sum(s > 1e-8 * s[0]))
    out = []
    for B in (U[:, :r], Vh[:r].conj().T):
        P = B @ B.conj().T; k = len(dims); T = P.reshape(tuple(dims) * 2)
        sp = []
        for l in range(k):
            other = [x for x in range(k) if x != l]
            red = np.einsum(T, list(range(2 * k)), [l, k + l]) if False else None
            Tm = np.moveaxis(T, [l, k + l], [0, k])  # rows l first
            Tm = Tm.reshape(dims[l], -1, dims[l], int(np.prod(dims) // dims[l]))
            red = np.einsum('aibi->ab', Tm)
            sp.append(np.sort(np.linalg.eigvalsh(red))[::-1])
        out.append(sp)
    return s[:3], out
