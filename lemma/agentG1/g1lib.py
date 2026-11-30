# agentG1 library: gamma = D(D1,D2), slice penalty, sector data. Self-contained (torch, complex128).
import torch, itertools, numpy as np
torch.set_default_dtype(torch.float64)
CD = torch.complex128

def Wop(Y, n):
    """W = (x)_i (id - Tr_i(.) I_i) applied to operator Y (3^n x 3^n). D(X,Y) = <X, W Y>."""
    T = Y.reshape((3,) * (2 * n))
    I3 = torch.eye(3, dtype=Y.dtype)
    for i in range(n):
        tr = torch.diagonal(T, dim1=i, dim2=n + i).sum(-1)
        Pt = torch.movedim(torch.einsum('...,ab->...ab', tr, I3), (-2, -1), (i, n + i))
        T = T - Pt
    return T.reshape(3 ** n, 3 ** n)

def Dform(X, Y, n):
    return torch.vdot(X.reshape(-1), Wop(Y, n).reshape(-1))

def ptr(C, J, n):
    T = C.reshape((3,) * (2 * n)); cur = list(range(n))
    for s in sorted(J, reverse=True):
        m = len(cur); p = cur.index(s); T = torch.diagonal(T, dim1=p, dim2=m + p).sum(-1); cur.pop(p)
    return T

def pair_pen(C, n):
    """sum_{i<j} ||Tr_ij C||^2  (zero iff C on the slice)."""
    return sum((ptr(C, J, n).abs() ** 2).sum() for J in itertools.combinations(range(n), 2))

def frame(P, n):
    """P: real params (4, D, 2) -> orthonormal x (D,2), y (D,2)."""
    X = torch.complex(P[0], P[1]); Y = torch.complex(P[2], P[3])
    x, _ = torch.linalg.qr(X); y, _ = torch.linalg.qr(Y)
    return x, y

def dyads(x, y):
    return torch.outer(x[:, 0], y[:, 0].conj()), torch.outer(x[:, 1], y[:, 1].conj())

def site_apply(C, n, ops):
    T = C.reshape((3,) * (2 * n)); I3 = torch.eye(3, dtype=C.dtype)
    for i, o in enumerate(ops):
        tr = torch.diagonal(T, dim1=i, dim2=n + i).sum(-1)
        Pt = torch.movedim(torch.einsum('...,ab->...ab', tr, I3) / 3, (-2, -1), (i, n + i))
        T = Pt if o == 'P' else T - Pt
    return T.reshape(3 ** n, 3 ** n)

def sectors(C, n):
    return {K: site_apply(C, n, ['P' if i in K else 'Q' for i in range(n)])
            for r in range(n + 1) for K in itertools.combinations(range(n), r)}

def sector_data(D1, D2, n):
    s1 = sectors(D1, n); s2 = sectors(D2, n)
    h = [0.] * (n + 1); g = [0.] * (n + 1); m = [0j] * (n + 1)
    for K in s1:
        k = len(K)
        h[k] += (s1[K].abs() ** 2).sum().item(); g[k] += (s2[K].abs() ** 2).sum().item()
        m[k] += complex(torch.vdot(s1[K].reshape(-1), s2[K].reshape(-1)))
    H1 = sum((1 - (-2) ** k) * h[k] for k in range(2, n + 1))
    return dict(h=h, g=g, m=m, H1=H1)

def ket(word, d=3):
    v = torch.zeros(d ** len(word), dtype=CD); idx = 0
    for w in word: idx = idx * d + w
    v[idx] = 1; return v

def report(x, y, rho, n):
    D1, D2 = dyads(x, y)
    C = D1 + rho * D2
    g = Dform(D1, D2, n); b1 = Dform(D1, D1, n).real; b2 = Dform(D2, D2, n).real
    sl = pair_pen(C, n).item() / max(rho, 1e-12) ** 2
    return dict(gamma=complex(g), absg=abs(complex(g)), beta1=b1.item(), beta2=b2.item(), slice=sl, rho=rho)
