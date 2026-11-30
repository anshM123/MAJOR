"""Vectorised version of ss_block (same formulas, dense 4-index arrays T[p,q,a,b]); validated against ss_block."""
import numpy as np
from scipy.special import gammaln
from scipy.linalg import eigh


def lC(n, k):
    k = np.asarray(k)
    out = np.full(k.shape, -np.inf)
    ok = (k >= 0) & (k <= n)
    out[ok] = gammaln(n + 1) - gammaln(k[ok] + 1) - gammaln(n - k[ok] + 1)
    return out


def tensors4(n, s):
    L = n + 1
    Lam = np.zeros((L, L, L, L)); Xi = np.zeros((L, L, L, L)); R = np.zeros((L, L, L, L))
    idx = np.arange(L)
    lCn = lC(n, idx)
    a = idx[:, None, None, None]; b = idx[None, :, None, None]
    for k in range(n + 1):
        m = n - k
        x = np.arange(k + 1)[None, None, :, None]; y = np.arange(k + 1)[None, None, None, :]
        # PT: al=x, be=y ; p=a-x+y, q=b-y+x
        lw = lC(k, x) + lC(m, a - x) + lC(k, y) + lC(m, b - y)
        p = a - x + y; q = b - y + x
        ok = np.isfinite(lw) & (p >= 0) & (p <= n) & (q >= 0) & (q <= n)
        P, Q, A, B = np.broadcast_arrays(p, q, a, b)
        LW = np.broadcast_to(lw, P.shape)
        P, Q, A, B, LW = P[ok], Q[ok], A[ok], B[ok], LW[ok]
        val = np.exp(LW - 0.5 * (lCn[A] + lCn[B] + lCn[P] + lCn[Q]))
        cl = np.exp(lC(n, np.array(k))) * (-s) ** (n - k)
        cr = np.exp(lC(n, np.array(k))) * (-s) ** k
        np.add.at(Xi, (P, Q, A, B), cl * val)
        np.add.at(R, (P, Q, A, B), cr * val)
        # TI: c=x, e=y ; p=a-x+y, q=b-x+y ; weight C(k,x)C(k,y)C(m,a-x)C(m,b-x)
        lw = lC(k, x) + lC(k, y) + lC(m, a - x) + lC(m, b - x)
        p = a - x + y; q = b - x + y
        ok = np.isfinite(lw) & (p >= 0) & (p <= n) & (q >= 0) & (q <= n)
        P, Q, A, B = np.broadcast_arrays(p, q, a, b)
        LW = np.broadcast_to(lw, P.shape)
        P, Q, A, B, LW = P[ok], Q[ok], A[ok], B[ok], LW[ok]
        val = np.exp(LW - 0.5 * (lCn[A] + lCn[B] + lCn[P] + lCn[Q]))
        np.add.at(Lam, (P, Q, A, B), cl * val)
    return Lam, Xi, R


def ss_pencil4(n, vD, T):
    Lam, Xi, R = T
    L = n + 1
    vD = np.asarray(vD); vD = vD / np.linalg.norm(vD)
    G = np.einsum('xyab,a,b->xy', Lam, vD.conj(), vD)
    Ginv = np.linalg.inv(G)
    A = np.einsum('xyab,b->axy', Lam, vD)            # A[p] = Lam(|D_p> v^T)
    B = np.einsum('xyab,b->axy', Xi, vD.conj())      # B[q] = Xi(|D_q> vbar^T)
    AG = A @ Ginv                                    # (p, x, y)
    # MS[(p,q),(a,b)] = (A_p Ginv B_q^T)[b, a] = sum_y AG[p,b,y] B[q,a,y]
    MS = np.einsum('pby,qay->pqab', AG, B).reshape(L * L, L * L)
    RS = R.reshape(L * L, L * L)
    F = np.zeros((L * L, L), dtype=MS.dtype)
    for bb in range(L):
        F[np.arange(L) * L + bb, bb] = vD
    return 0.5 * (MS + MS.conj().T), 0.5 * (RS + RS.T), F


def ritz4(MS, RS, F, want_min=True):
    Qc, _ = np.linalg.qr(RS @ F, mode='complete')
    C = Qc[:, F.shape[1]:]
    evd = eigh(C.conj().T @ MS @ C, C.conj().T @ RS @ C, eigvals_only=True)
    ev = eigh(MS, RS, eigvals_only=True) if want_min else None
    return ev, evd
