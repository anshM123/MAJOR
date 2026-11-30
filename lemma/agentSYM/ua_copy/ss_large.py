"""SS-block Ritz bounds for balanced Dicke D(n, n/2) at large n, solved per charge sector c = p+q (exact block structure).
Precision guard: estimated digits lost = n*log10((1+s)/(1-s))."""
import numpy as np, sys, time
from scipy.linalg import eigh
from ss_fast import tensors4
def sector_ritz(n, s, k, T=None):
    Lam, Xi, R = T if T is not None else tensors4(n, s)
    L = n + 1
    vD = np.zeros(L); vD[k] = 1
    G = np.einsum('xyab,a,b->xy', Lam, vD, vD); Ginv = np.linalg.inv(G)
    A = np.einsum('xyab,b->axy', Lam, vD); B = np.einsum('xyab,b->axy', Xi, vD)
    AG = A @ Ginv
    MS = np.einsum('pby,qay->pqab', AG, B)
    top = -np.inf; low = np.inf
    for c in range(2 * n + 1):
        idx = [(p, c - p) for p in range(L) if 0 <= c - p <= n]
        P = np.array([i[0] for i in idx]); Q = np.array([i[1] for i in idx])
        Ms = MS[P[:, None], Q[:, None], P[None, :], Q[None, :]]; Ms = 0.5 * (Ms + Ms.T)
        Rs = R[P[:, None], Q[:, None], P[None, :], Q[None, :]]; Rs = 0.5 * (Rs + Rs.T)
        ev = eigh(Ms, Rs, eigvals_only=True); low = min(low, ev.min())
        # forced vector in this sector: X = v g^T with g = D_b, b = c - k  -> coordinate (k, c-k)
        f = np.array([1.0 if (p == k) else 0.0 for p, q in idx])
        if f.any():
            Qc, _ = np.linalg.qr((Rs @ f)[:, None], mode='complete'); Cc = Qc[:, 1:]
            if Cc.shape[1] == 0: continue
            ev = eigh(Cc.T @ Ms @ Cc, Cc.T @ Rs @ Cc, eigvals_only=True)
        top = max(top, ev.max())
    return top, low
if __name__ == '__main__':
    for s in [float(x) for x in sys.argv[1].split(',')]:
        out = []
        for n in [int(x) for x in sys.argv[2].split(',')]:
            lost = n * np.log10((1 + s) / (1 - s))
            if lost > 11: continue
            t = time.time(); top, low = sector_ritz(n, s, n // 2)
            out.append(f"n={n}:{top:.4f}/{low:.4f}")
        print(f"s={s}: " + "  ".join(out), flush=True)
