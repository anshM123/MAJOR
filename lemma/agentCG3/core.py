"""Core helpers for CGSL_n (agent CG3).
Frames U,V : 2 x d^n (columns orthonormal), stored as torch tensors (2, d, ..., d).
P_S[(k,l),(k',l')] = <u_k v_l | L_S | u_k' v_l'>,  L_S = prod_{j in S}(I - F_j).
g(P) = r2+r3+r4-r1 (signed Wootters concurrence) = inf_{|det M|=1} vec(M)^dag P^Gamma vec(M).
"""
import itertools, numpy as np, torch
torch.set_default_dtype(torch.float64)
CT = torch.complex128
sy = np.array([[0, -1j], [1j, 0]]); Jnp = np.kron(sy, sy)
J = torch.tensor(Jnp, dtype=CT)

def subsets(n):
    for r in range(n + 1):
        for S in itertools.combinations(range(n), r):
            yield S

def nonempty(n):
    return [S for S in subsets(n) if S]

def marg(X, Y, K, n):
    """R[k',k] = Tr_{K^c} |x_k'><y_k| as (2,2,dK,dK) for X,Y of shape (2,d..d)."""
    rest = [j for j in range(n) if j not in K]
    letters = 'abcdefghij'
    xs = 'p' + letters[:n]
    ys = 'q' + ''.join(letters[j] if j in rest else letters[j].upper() for j in range(n))
    out = 'pq' + ''.join(letters[j] for j in K) + ''.join(letters[j].upper() for j in K)
    R = torch.einsum(f'{xs},{ys}->{out}', X, Y.conj())
    dK = int(np.prod([X.shape[1 + j] for j in K])) if K else 1
    return R.reshape(2, 2, dK, dK)

def fmats(U, V, n):
    """f_K[k,l,k',l'] = <u_k v_l|F_K|u_k' v_l'> for all K."""
    out = {}
    for K in subsets(n):
        RU = marg(U, U, K, n)   # [k',k,c,a]
        RV = marg(V, V, K, n)   # [l',l,a,c]
        out[K] = torch.einsum('xkca,ylac->klxy', RU, RV).reshape(4, 4)
    return out

def Pmats(U, V, n):
    f = fmats(U, V, n); P = {}
    for S in nonempty(n):
        acc = 0
        for K in subsets(n):
            if set(K) <= set(S):
                acc = acc + (-1) ** len(K) * f[K]
        P[S] = acc
    return P

def PT(P):
    return P.reshape(2, 2, 2, 2).permute(0, 3, 2, 1).reshape(4, 4)

def gval(P):
    """signed concurrence, numpy, no grad."""
    P = P.detach().numpy() if torch.is_tensor(P) else P
    P = (P + P.conj().T) / 2
    w, Q = np.linalg.eigh(P)
    sq = Q @ np.diag(np.sqrt(np.clip(w, 0, None))) @ Q.conj().T
    R = sq @ Jnp @ P.conj() @ Jnp @ sq
    r = np.sort(np.sqrt(np.clip(np.linalg.eigvalsh((R + R.conj().T) / 2), 0, None)))[::-1]
    return r[1] + r[2] + r[3] - r[0]

def gtorch(P):
    P = (P + P.conj().T) / 2
    w, Q = torch.linalg.eigh(P)
    sq = Q @ torch.diag(torch.sqrt(torch.clamp(w, min=0)).to(CT)) @ Q.conj().T
    R = sq @ J @ P.conj() @ J @ sq
    ev = torch.linalg.eigvalsh((R + R.conj().T) / 2)
    r = torch.sqrt(torch.clamp(ev, min=1e-30)).flip(0)
    return r[1] + r[2] + r[3] - r[0]

def orth2(a, b):
    a = a / torch.linalg.norm(a); b = b - torch.vdot(a, b) * a
    return a, b / torch.linalg.norm(b)

def frame_from(p, n, d):
    D = d ** n; z = torch.complex(p[:4 * D], p[4 * D:8 * D]).reshape(4, D)
    u0, u1 = orth2(z[0], z[1]); v0, v1 = orth2(z[2], z[3]); sh = (d,) * n
    return torch.stack([u0, u1]).reshape((2,) + sh), torch.stack([v0, v1]).reshape((2,) + sh)

def frame_np(u0, u1, v0, v1, n, d):
    t = lambda a: torch.tensor(np.asarray(a, dtype=complex).reshape(-1), dtype=CT)
    a, b = orth2(t(u0), t(u1)); c, e = orth2(t(v0), t(v1)); sh = (d,) * n
    return torch.stack([a, b]).reshape((2,) + sh), torch.stack([c, e]).reshape((2,) + sh)

def Mnorm(q):
    M = torch.complex(q[:4], q[4:8]).reshape(2, 2)
    return M / torch.sqrt(torch.abs(torch.linalg.det(M)) + 1e-300)

def ellM(P, M):
    v = M.reshape(-1)
    return torch.real(v.conj() @ PT(P) @ v)

def weights_t(n, t):
    return {S: t ** (len(S) - 1) for S in nonempty(n)}

def weights_G(n, m):
    """G_m = (n/m) E_{|K|=m} sum_{S subset K} g(P_S): weight of S = (n/m) C(n-|S|, m-|S|)/C(n,m)."""
    from math import comb
    return {S: (n / m) * comb(n - len(S), m - len(S)) / comb(n, m) if len(S) <= m else 0.0 for S in nonempty(n)}

def total(U, V, n, w):
    P = Pmats(U, V, n)
    return sum(w[S] * gval(P[S]) for S in w if w[S] != 0), P
