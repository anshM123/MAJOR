"""Weaker variants (V4) evaluated at given points.
 gsci_min : min over 'logical-site' contractions C' = (A Y)(B Z)^dag, A,B: C^2_L (x) C^3_i -> C^2, of R_{n-1}(C')
            (contains every ordinary contraction A = I_2 (x) <x| ; rank C' <= 2 always)
 dsci     : defect version D_k(X) = q_k(X) - (1-s)^{k-1}(|X|^2 - s|X|_1^2)
"""
import sys, numpy as np, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentREM')
from remlib import *


def site_vectors(Y, n, i):
    """Y (3^n x 2) -> 6 vectors y_{k,a} = <a|_i y_k  in C^{3^{n-1}}, as (6, D')"""
    T = Y.T.reshape(2, *([3] * n)).movedim(i + 1, 1).reshape(2, 3, -1)
    return T.reshape(6, -1)


def gsci_min(Y, Z, n, i, s=s0, starts=10, iters=300, rng=None, want_arg=False):
    rng = rng or np.random.default_rng(0)
    Yb = site_vectors(Y, n, i).numpy(); Zb = site_vectors(Z, n, i).numpy()
    D1 = 3 ** (n - 1)
    best = np.inf; arg = None
    for st in range(starts):
        Bm = rng.standard_normal((2, 6)) + 1j * rng.standard_normal((2, 6))
        val = np.inf
        for it in range(iters):
            # fix B: z'_m = sum_q conj? use z'_m = sum_q B[m,q] Zb[q]; C' = sum_m y'_m z'_m^dag, y'_m = sum_p A[m,p] Yb[p]
            zp = Bm @ Zb  # (2, D1)
            basis = [np.outer(Yb[p], zp[m].conj()) for m in range(2) for p in range(6)]  # A-index (m,p)
            l, a = genq(basis, n - 1, s)
            Am = a.reshape(2, 6)
            yp = Am @ Yb
            basis = [np.outer(yp[m], Zb[p].conj()) for m in range(2) for p in range(6)]  # linear in conj(B)
            l2, b = genq(basis, n - 1, s)
            Bm = b.reshape(2, 6).conj()
            if abs(l2 - val) < 1e-13: val = l2; break
            val = l2
        if val < best: best, arg = val, (Am.copy(), Bm.copy())
    return (best, arg) if want_arg else best


def genq(basis, k, s):
    Xs = torch.tensor(np.array(basis))
    BX = torch.stack([applyB(X, k, s) for X in Xs])
    A = torch.einsum('kij,lij->kl', Xs.conj(), BX).numpy(); B = torch.einsum('kij,lij->kl', Xs.conj(), Xs).numpy()
    A = (A + A.conj().T) / 2; B = (B + B.conj().T) / 2
    return gen_min(A, B)


def tn2(Y, Z):
    """|Y Z^dag|^2 and |YZ^dag|_1^2 for rank-2 factors"""
    GY = Y.conj().T @ Y; GZ = Z.conj().T @ Z
    f2 = torch.einsum('ij,ji->', GY, GZ.T.conj().T).real if False else torch.trace(GY @ GZ.T.conj().T.conj()).real
    f2 = (Y @ Z.conj().T).abs().pow(2).sum()
    det = (torch.linalg.det(GY) * torch.linalg.det(GZ)).real.clamp(min=0)
    return f2, f2 + 2 * det.sqrt()


def Dk(Y, Z, k, s=s0):
    C = from_YZ(Y, Z)
    f2, t2 = tn2(Y, Z)
    return q(C, k, s) - (1 - s) ** (k - 1) * (f2 - s * t2), f2


def dsci_min(Y, Z, n, s=s0, starts=8, rng=None):
    """min over sites and unit x,y of D_{n-1}(<x|C|y>)/|.|^2  (torch LBFGS over x,y)"""
    rng = rng or np.random.default_rng(0)
    best = np.inf
    C = from_YZ(Y, Z)
    for i in range(n):
        for st in range(starts):
            P = torch.tensor(rng.standard_normal(12), requires_grad=True)
            opt = torch.optim.LBFGS([P], max_iter=200, line_search_fn='strong_wolfe')
            def f():
                x = torch.complex(P[0:3], P[3:6]); y = torch.complex(P[6:9], P[9:12])
                Yc = torch.einsum('a,iab->ib', x.conj(), Y.T.reshape(2, *([3] * n)).movedim(i + 1, 1).reshape(2, 3, -1)).T
                Zc = torch.einsum('a,iab->ib', y.conj(), Z.T.reshape(2, *([3] * n)).movedim(i + 1, 1).reshape(2, 3, -1)).T
                Dv, f2 = Dk(Yc, Zc, n - 1, s)
                return Dv / f2
            def cl():
                opt.zero_grad(); v = f(); v.backward(); return v
            try:
                opt.step(cl)
            except Exception:
                pass
            with torch.no_grad():
                best = min(best, f().item())
    return best
