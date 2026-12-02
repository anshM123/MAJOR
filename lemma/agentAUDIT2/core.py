# Independent core for AUDIT2. Written from the DEFINITIONS (agentLIFT PROOF.md sec. 0-1),
# not from any author code.  Vectors on A (x) B are matrices X[a,b] (dA x dB).
# Two-copy tensors T[a1,b1,a2,b2].  F_A swaps a1<->a2, F_B swaps b1<->b2.
import torch
torch.set_default_dtype(torch.float64)
CD = torch.complex128

def two(x, y):
    return torch.einsum('ab,cd->abcd', x, y)

def FA(T):
    return T.permute(2, 1, 0, 3)

def FB(T):
    return T.permute(0, 3, 2, 1)

def L(T, S):
    """apply L_S = prod_{j in S}(I - F_j); S is a string subset of 'AB'"""
    if 'A' in S:
        T = T - FA(T)
    if 'B' in S:
        T = T - FB(T)
    return T

def ip(P, Q):
    return (P.conj() * Q).sum()

def zeta(S, u0, u, v0, v):
    # <u0 (x) v | L_S | u (x) v0>
    return ip(two(u0, v), L(two(u, v0), S))

def E(S, x, y):
    T = two(x, y)
    return ip(T, L(T, S)).real

def Dsq(x, y):
    return (ip(x, x) * ip(y, y)).real - ip(x, y).abs() ** 2

def DAsq(x, y):
    T = two(x, y)
    W = T - FA(T)
    W = W + FB(W)
    return 0.5 * ip(T, W).real

def DBsq(x, y):
    T = two(x, y)
    W = T - FB(T)
    W = W + FA(W)
    return 0.5 * ip(T, W).real

SETS = ['A', 'B', 'AB']

def Zmat(S, u0, us, v0, vs):
    K = len(us)
    return torch.stack([torch.stack([zeta(S, u0, us[k], v0, vs[l]) for l in range(K)]) for k in range(K)])

def tnorm(M):
    return torch.linalg.svdvals(M).sum()

def amah_terms(u0, us, v0, vs, t):
    """returns (LHS_diag, LHS_trace, RHS) of AMAH_2(t)"""
    K = len(us)
    w = {'A': t, 'B': t, 'AB': t * t}
    Z = {S: Zmat(S, u0, us, v0, vs) for S in SETS}
    lhs_d = sum(w[S] * Z[S].diagonal().abs().sum() for S in SETS)
    lhs_t = sum(w[S] * tnorm(Z[S]) for S in SETS)
    DU = torch.sqrt(sum(Dsq(u0, u) for u in us))
    DV = torch.sqrt(sum(Dsq(v0, v) for v in vs))
    e0 = sum(w[S] * E(S, u0, v0) for S in SETS)
    E1 = sum(w[S] * E(S, us[k], vs[l]) for S in SETS for k in range(K) for l in range(K))
    rhs = t * DU * DV + torch.sqrt(e0 * E1)
    return lhs_d, lhs_t, rhs

def split_terms(u0, us, v0, vs):
    """Theorem 2 strong split form at t=1: LHS = sum ||Z_S||_1, mid = DA DA + DB DB + sum sqrt(E0 E1)"""
    K = len(us)
    lhs = sum(tnorm(Zmat(S, u0, us, v0, vs)) for S in SETS)
    DAU = torch.sqrt(sum(DAsq(u0, u) for u in us)); DAV = torch.sqrt(sum(DAsq(v0, v) for v in vs))
    DBU = torch.sqrt(sum(DBsq(u0, u) for u in us)); DBV = torch.sqrt(sum(DBsq(v0, v) for v in vs))
    mid = DAU * DAV + DBU * DBV
    for S in SETS:
        e0 = E(S, u0, v0)
        e1 = sum(E(S, us[k], vs[l]) for k in range(K) for l in range(K))
        mid = mid + torch.sqrt(torch.clamp(e0 * e1, min=0))
    return lhs, mid

# ---------- FS (d_A = 2) from the definition ----------
EPS = torch.tensor([[0., 1.], [-1., 0.]], dtype=CD)

def Sbeta(X0, X, b, bp):
    """S_beta(X0,X) = X0_beta eps X_beta^T - X_beta eps X0_beta^T for plane beta={b<bp}"""
    X0b = X0[:, [b, bp]]; Xb = X[:, [b, bp]]
    return X0b @ EPS @ Xb.T - Xb @ EPS @ X0b.T

def detpair(P, Q):
    return torch.trace(P) * torch.trace(Q) - torch.trace(P @ Q)

def planes(d):
    return [(b, bp) for b in range(d) for bp in range(b + 1, d)]

def Mhat(u0, us, v0, vs):
    dB = u0.shape[1]
    pl = planes(dB)
    K = len(us)
    Su = [Sbeta(u0, us[k], *p) for k in range(K) for p in pl]
    Sv = [Sbeta(v0, vs[l], *p) for l in range(K) for p in pl]
    return torch.stack([torch.stack([detpair(a, b) for b in Sv]) for a in Su])

def fs_terms(u0, us, v0, vs):
    """Theorem 1 at d_A=2: LHS = ||Z_A||_1 + 1/4 ||Mhat||_1 ; RHS = DA_U DA_V + sqrt(E0 E1)"""
    K = len(us)
    lhs = tnorm(Zmat('A', u0, us, v0, vs)) + 0.25 * tnorm(Mhat(u0, us, v0, vs))
    DAU = torch.sqrt(sum(DAsq(u0, u) for u in us)); DAV = torch.sqrt(sum(DAsq(v0, v) for v in vs))
    e0 = E('A', u0, v0)
    e1 = sum(E('A', us[k], vs[l]) for k in range(K) for l in range(K))
    return lhs, DAU * DAV + torch.sqrt(torch.clamp(e0 * e1, min=0))

def crandn(*shape, gen=None):
    return torch.complex(torch.randn(*shape, generator=gen), torch.randn(*shape, generator=gen))
