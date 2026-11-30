"""Adversarial minimisation of  [q(C) - c q(C Q)] / ||C||^2  over rank-2 C = (BR U)(V)^*,
range in span(BR) (an isometry H' -> H), co-range arbitrary (or in span(BC) if given).  Analytic gradients."""
import numpy as np
from scipy.optimize import minimize
from d2lib import Wmap

def adv_min(BR, dims, Q=None, c=1.0, BC=None, nst=8, rng=None, maxiter=4000, rank=2, return_C=False):
    rng = np.random.default_rng(0) if rng is None else rng
    D = BR.shape[0]; kr = BR.shape[1]
    BC = np.eye(D, dtype=complex) if BC is None else BC
    kc = BC.shape[1]
    nU, nV = kr * rank, kc * rank
    def unpack(x):
        z = x[:len(x) // 2] + 1j * x[len(x) // 2:]
        return z[:nU].reshape(kr, rank), z[nU:].reshape(kc, rank)
    def fg(x):
        U, V = unpack(x)
        A = BR @ U; Bv = BC @ V
        C = A @ Bv.conj().T
        WC = Wmap(C, dims)
        qq = np.real(np.vdot(C, WC))
        gA = 2 * WC @ Bv; gB = 2 * WC.conj().T @ A
        if Q is not None and c != 0:
            BQ = Q @ Bv
            CQ = A @ BQ.conj().T
            WQ = Wmap(CQ, dims)
            qq -= c * np.real(np.vdot(CQ, WQ))
            gA -= c * 2 * WQ @ BQ
            gB -= c * 2 * Q.conj().T @ (WQ.conj().T @ A)
        nn = np.real(np.vdot(C, C))
        gnA = 2 * C @ Bv; gnB = 2 * C.conj().T @ A
        f = qq / nn
        GA = (gA - f * gnA) / nn; GB = (gB - f * gnB) / nn
        gU = BR.conj().T @ GA; gV = BC.conj().T @ GB
        g = np.concatenate([gU.reshape(-1), gV.reshape(-1)])
        return f, np.concatenate([g.real, g.imag])
    best = (np.inf, None)
    for s in range(nst):
        x0 = rng.standard_normal(2 * (nU + nV))
        res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter, 'gtol': 1e-11, 'ftol': 1e-15})
        if res.fun < best[0]:
            best = (res.fun, res.x)
    if return_C:
        U, V = unpack(best[1])
        return best[0], (BR @ U) @ (BC @ V).conj().T
    return best[0]
