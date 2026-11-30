"""Rayleigh-Ritz of the anchor pencil (M_v^Gamma, R) on S = End(Sym^n C^2) = span{|D_a><D_b|} (the j = n/2 block of the
S_n-commutant), for v in Sym^n(C^2) given by Dicke coefficients. Closed-form binomial sums; arbitrary precision via mpmath.
Any Ritz value > 1 certifies lambda_max(T_v) > 1 (v is not an anchor); Ritz values are lower bounds on lambda_max(T_v)
(on the complement of the forced eigenvalue-1 space) and upper bounds on lambda_min(T_v).

Sym-blocks (Dicke basis, |J| = k, m = n - k):
  PT_k(|D_a><D_b|)[p,q]  = sum_{al,be} C(k,al)C(m,a-al)C(k,be)C(m,b-be) / sqrt(C(n,a)C(n,b)C(n,p)C(n,q)),  p=a-al+be, q=b-be+al
  TI_k(|D_a><D_b|)[p,q]  = sum_{c,e}  C(k,c)C(k,e)C(m,a-c)C(m,b-c)        / sqrt(C(n,a)C(n,b)C(n,p)C(n,q)),  p=a-c+e,  q=b-c+e
  Lam^{(x)n} = sum_k C(n,k)(-s)^{n-k} TI_k ;  Xi^{(x)n} = sum_k C(n,k)(-s)^{n-k} PT_k ;  R = sum_k C(n,k)(-s)^k PT_k.
"""
import numpy as np
import mpmath as mp
from math import comb


def _C(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def tensors(n, s, prec=None):
    """return 4-index maps (as dicts of sparse entries) Lam[(p,q,a,b)], Xi, R; exact rationals if s is a Fraction."""
    one = mp.mpf(1) if prec else 1.0
    if prec:
        mp.mp.dps = prec
        s = mp.mpf(s)
    Lam = {}; Xi = {}; R = {}
    for k in range(n + 1):
        m = n - k
        cl = _C(n, k) * (-s) ** (n - k)
        cr = _C(n, k) * (-s) ** k
        for a in range(n + 1):
            for b in range(n + 1):
                den_ab = _C(n, a) * _C(n, b)
                for x in range(0, min(k, a) + 1):
                    w1 = _C(k, x) * _C(m, a - x)
                    if w1 == 0: continue
                    for y in range(0, min(k, b) + 1):
                        # PT: al=x, be=y
                        w2 = _C(k, y) * _C(m, b - y)
                        if w2:
                            p = a - x + y; q = b - y + x
                            val = one * (w1 * w2) / mp.sqrt(den_ab * _C(n, p) * _C(n, q)) if prec else \
                                (w1 * w2) / np.sqrt(float(den_ab) * _C(n, p) * _C(n, q))
                            Xi[(p, q, a, b)] = Xi.get((p, q, a, b), 0) + cl * val
                            R[(p, q, a, b)] = R.get((p, q, a, b), 0) + cr * val
                    # TI: c = x (ones traced), e = y (ones added)
                    if b - x < 0: continue
                    w3 = _C(m, b - x) * _C(k, x)
                    if w3 == 0: continue
                    for y in range(0, k + 1):
                        p = a - x + y; q = b - x + y
                        if p > n or q > n: continue
                        val = (_C(k, x) * _C(m, a - x)) * w3 // _C(k, x) * 0  # placeholder (overwritten)
                        num = _C(k, x) * _C(k, y) * _C(m, a - x) * _C(m, b - x)
                        val = one * num / mp.sqrt(den_ab * _C(n, p) * _C(n, q)) if prec else \
                            num / np.sqrt(float(den_ab) * _C(n, p) * _C(n, q))
                        Lam[(p, q, a, b)] = Lam.get((p, q, a, b), 0) + cl * val
    return Lam, Xi, R


def apply4(T4, Z, n, prec=None):
    out = mp.matrix(n + 1, n + 1) if prec else np.zeros((n + 1, n + 1), dtype=np.result_type(Z, float))
    for (p, q, a, b), c in T4.items():
        z = Z[a, b]
        if z != 0:
            out[p, q] += c * z
    return out


def ss_pencil(n, s, vD, prec=None, T=None):
    """reduced pencil on S. vD: Dicke coefficients (length n+1). Returns MS, RS, F (float64 or mpmath)."""
    Lam, Xi, R = T if T is not None else tensors(n, s, prec)
    D = (n + 1) ** 2
    if prec:
        vD = [mp.mpmathify(x) for x in vD]
        nv = mp.sqrt(sum(abs(x) ** 2 for x in vD)); vD = [x / nv for x in vD]
        def outer(x, y):
            M = mp.matrix(n + 1, n + 1)
            for i in range(n + 1):
                for j in range(n + 1):
                    M[i, j] = x[i] * y[j]
            return M
        conj = lambda x: [mp.conj(t) for t in x]
        G = apply4(Lam, outer(conj(vD), vD), n, prec)
        Ginv = G ** -1
        e = lambda i: [mp.mpf(1) if t == i else mp.mpf(0) for t in range(n + 1)]
        A = [apply4(Lam, outer(e(p), vD), n, prec) for p in range(n + 1)]
        B = [apply4(Xi, outer(e(q), conj(vD)), n, prec) for q in range(n + 1)]
        MS = mp.matrix(D, D); RS = mp.matrix(D, D)
        for p in range(n + 1):
            AG = A[p] * Ginv
            for q in range(n + 1):
                C = AG * B[q].T
                for a in range(n + 1):
                    for b in range(n + 1):
                        MS[p * (n + 1) + q, a * (n + 1) + b] = C[b, a]
        for (p, q, a, b), c in R.items():
            RS[p * (n + 1) + q, a * (n + 1) + b] += c
        F = mp.matrix(D, n + 1)
        for b in range(n + 1):
            for a in range(n + 1):
                F[a * (n + 1) + b, b] = vD[a]
        return MS, RS, F
    vD = np.asarray(vD, dtype=complex if np.iscomplexobj(vD) else float)
    vD = vD / np.linalg.norm(vD)
    G = apply4(Lam, np.outer(vD.conj(), vD), n)
    Ginv = np.linalg.inv(G)
    E = np.eye(n + 1)
    A = [apply4(Lam, np.outer(E[p], vD), n) for p in range(n + 1)]
    B = [apply4(Xi, np.outer(E[q], vD.conj()), n) for q in range(n + 1)]
    MS = np.zeros((D, D), dtype=np.result_type(vD, float))
    for p in range(n + 1):
        AG = A[p] @ Ginv
        for q in range(n + 1):
            C = AG @ B[q].T
            MS[p * (n + 1) + q, :] = C.T.reshape(-1)       # column index a*(n+1)+b  <- C[b,a]
    RS = np.zeros((D, D))
    for (p, q, a, b), c in R.items():
        RS[p * (n + 1) + q, a * (n + 1) + b] += c
    F = np.zeros((D, n + 1), dtype=MS.dtype)
    for b in range(n + 1):
        F[np.arange(n + 1) * (n + 1) + b, b] = vD
    return 0.5 * (MS + MS.conj().T), 0.5 * (RS + RS.T), F


def ritz(MS, RS, F):
    from scipy.linalg import eigh
    ev = eigh(MS, RS, eigvals_only=True)
    Qc, _ = np.linalg.qr(RS @ F, mode='complete')
    C = Qc[:, F.shape[1]:]
    evd = eigh(C.conj().T @ MS @ C, C.conj().T @ RS @ C, eigvals_only=True)
    return ev, evd


def dicke_coeffs(n, k):
    c = np.zeros(n + 1); c[k] = 1; return c
