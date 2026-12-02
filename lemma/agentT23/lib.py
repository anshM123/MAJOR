"""agentT23 library: CGSL_n / AH_n quantities from two-copy operators (numpy + torch).
Conventions (agentAH3 / agentCG3):
  two-copy space H(x)H, H=(C^d)^{(x)n};  F_j swaps the copies at site j;  L_S = prod_{j in S}(1-F_j)
  P_S[(k,l),(k',l')] = <u_k v_l | L_S | u_k' v_l'>          (4x4 PSD)
  g(P) = r2+r3+r4-r1 = inf_{|det M|=1} vec(M)^dag P^Gamma vec(M)   (signed Wootters concurrence)
  zeta_S = <u0 v1|L_S|u1 v0>, E^S_a = <u_a v_a|L_S|u_a v_a>, delta_S = |zeta_S| - sqrt(E0 E1)  (>= -g/2)
  Pi_T = prod_{j in T} P^a_j prod_{j notin T} P^s_j ;  (D^K_X)^2 = 2<x0 x1|Pi_K|x0 x1>, K odd
CGSL_n(t) with budget R:   sum_{S != 0} t^{|S|-1} g(P_S) >= -2 R,   R = D_U D_V (=1 orthonormal) or sitewise
   Rsite = sum_j D^j_U D^j_V   (no D^{ABC} term)  ['Dc0' of agentAH3]
"""
import itertools, numpy as np, torch
torch.set_default_dtype(torch.float64)
torch.set_num_threads(1)
CT = torch.complex128
sy = np.array([[0, -1j], [1j, 0]]); Jnp = np.kron(sy, sy); Jt = torch.tensor(Jnp, dtype=CT)

def subsets(n):
    return [S for r in range(n + 1) for S in itertools.combinations(range(n), r)]

def nonempty(n):
    return [S for S in subsets(n) if S]

_cache = {}
def ops(n, d):
    """dict with swap matrices F_j, L_S, Pi_T on the two-copy space (real, D^2 x D^2)."""
    key = (n, d)
    if key in _cache: return _cache[key]
    D = d ** n
    # index of |i_1..i_n> (x) |j_1..j_n>
    idx = np.arange(D * D).reshape((d,) * (2 * n))
    F = []
    for j in range(n):
        perm = np.swapaxes(idx, j, n + j).reshape(-1)
        M = np.zeros((D * D, D * D)); M[np.arange(D * D), perm] = 1.0
        F.append(M)
    I = np.eye(D * D)
    L = {}
    for S in subsets(n):
        M = I.copy()
        for j in S: M = M @ (I - F[j])
        L[S] = M
    Pi = {}
    for T in subsets(n):
        M = I.copy()
        for j in range(n): M = M @ ((I - F[j]) / 2 if j in T else (I + F[j]) / 2)
        Pi[T] = M
    out = dict(F=F, L=L, Pi=Pi, Lt={S: torch.tensor(L[S]) for S in L}, Pit={T: torch.tensor(Pi[T]) for T in Pi})
    _cache[key] = out
    return out

def kron(*a):
    out = np.array([1.0 + 0j])
    for x in a: out = np.kron(out, x)
    return out

def ket(s, d=2):
    v = np.zeros(d ** len(s), dtype=complex); v[int(s, d)] = 1; return v

# ---------------- numpy evaluation ----------------
def Pmats_np(U, V, n, d):
    """U,V: lists of two vectors of length d^n. returns dict S -> 4x4 P_S (S nonempty and empty)."""
    O = ops(n, d)
    W = np.stack([np.kron(U[k], V[l]) for k in range(2) for l in range(2)], axis=1)  # D^2 x 4
    return {S: W.conj().T @ O['L'][S] @ W for S in subsets(n)}

def gval(P):
    P = (P + P.conj().T) / 2
    w, Q = np.linalg.eigh(P)
    sq = Q @ np.diag(np.sqrt(np.clip(w, 0, None))) @ Q.conj().T
    R = sq @ Jnp @ P.conj() @ Jnp @ sq
    r = np.sort(np.sqrt(np.clip(np.linalg.eigvalsh((R + R.conj().T) / 2), 0, None)))[::-1]
    return r[1] + r[2] + r[3] - r[0]

def Dcomp_np(x0, x1, n, d):
    O = ops(n, d); w = np.kron(x0, x1)
    return {K: 2 * float(np.real(w.conj() @ O['Pi'][K] @ w)) for K in subsets(n) if len(K) % 2 == 1}

def wedge(x0, x1):
    return np.sqrt(max(np.vdot(x0, x0).real * np.vdot(x1, x1).real - abs(np.vdot(x0, x1)) ** 2, 0))

def sectors_np(U, V, n, d):
    P = Pmats_np(U, V, n, d)
    return {S: gval(P[S]) for S in nonempty(n)}

def zeta_np(U, V, n, d):
    O = ops(n, d)
    z = {}; E0 = {}; E1 = {}
    a = np.kron(U[0], V[1]); b = np.kron(U[1], V[0]); c0 = np.kron(U[0], V[0]); c1 = np.kron(U[1], V[1])
    for S in nonempty(n):
        L = O['L'][S]
        z[S] = a.conj() @ L @ b; E0[S] = (c0.conj() @ L @ c0).real; E1[S] = (c1.conj() @ L @ c1).real
    return z, E0, E1

def budgets_np(U, V, n, d):
    DU = Dcomp_np(U[0], U[1], n, d); DV = Dcomp_np(V[0], V[1], n, d)
    out = {K: np.sqrt(max(DU[K], 0) * max(DV[K], 0)) for K in DU}
    return out, wedge(U[0], U[1]) * wedge(V[0], V[1])

def report(U, V, n, d, t=2/3, c=0.0):
    g = sectors_np(U, V, n, d); BK, DD = budgets_np(U, V, n, d)
    lhs = sum(t ** (len(S) - 1) * g[S] for S in g)
    Rs = sum(BK[K] for K in BK if len(K) == 1) + c * sum(BK[K] for K in BK if len(K) == 3)
    return g, BK, DD, lhs, Rs

# ---------------- torch (differentiable) ----------------
def gtorch(P):
    P = (P + P.conj().T) / 2
    w, Q = torch.linalg.eigh(P)
    sq = Q @ torch.diag(torch.sqrt(torch.clamp(w, min=0)).to(CT)) @ Q.conj().T
    R = sq @ Jt @ P.conj() @ Jt @ sq
    ev = torch.linalg.eigvalsh((R + R.conj().T) / 2)
    r = torch.sqrt(torch.clamp(ev, min=1e-30)).flip(0)
    return r[1] + r[2] + r[3] - r[0]

def orth2(a, b):
    a = a / torch.linalg.norm(a); b = b - torch.vdot(a, b) * a
    return a, b / torch.linalg.norm(b)

def frame_t(p, n, d):
    D = d ** n; z = torch.complex(p[:4 * D], p[4 * D:8 * D]).reshape(4, D)
    u0, u1 = orth2(z[0], z[1]); v0, v1 = orth2(z[2], z[3])
    return [u0, u1], [v0, v1]

def tkron(a, b):
    return (a[:, None] * b[None, :]).reshape(-1)

def Pmats_t(U, V, n, d, sectors=None):
    O = ops(n, d)
    W = torch.stack([tkron(U[k], V[l]) for k in range(2) for l in range(2)], dim=1)
    secs = sectors if sectors is not None else nonempty(n)
    return {S: W.conj().T @ O['Lt'][S].to(CT) @ W for S in secs}

def Dcomp_t(x0, x1, n, d):
    O = ops(n, d); w = tkron(x0, x1)
    return {K: 2 * torch.real(w.conj() @ (O['Pit'][K].to(CT) @ w)) for K in subsets(n) if len(K) % 2 == 1}

def sq(x): return torch.sqrt(torch.clamp(x, min=1e-300))

def budget_t(U, V, n, d, coef):
    """coef: dict |K| -> coefficient, budget = sum_K coef[|K|] D^K_U D^K_V ;  coef='DD' -> D_U D_V (=1)."""
    if coef == 'DD': return torch.tensor(1.0)
    DU = Dcomp_t(U[0], U[1], n, d); DV = Dcomp_t(V[0], V[1], n, d)
    return sum(coef.get(len(K), 0.0) * sq(DU[K]) * sq(DV[K]) for K in DU)

def frame_np_from(p, n, d):
    U, V = frame_t(torch.tensor(p), n, d)
    return [x.detach().numpy() for x in U], [x.detach().numpy() for x in V]

# ---------------- families (n=3, any d) ----------------
def families(d=2):
    e = np.eye(d, dtype=complex)
    phi = sum(np.kron(e[i], e[i]) for i in range(d)) / np.sqrt(d)
    om = np.exp(2j * np.pi / d)
    phim = sum(om ** i * np.kron(e[i], e[i]) for i in range(d)) / np.sqrt(d)   # orthogonal max. entangled
    psi = (np.kron(e[0], e[1]) + np.kron(e[1], e[0])) / np.sqrt(2)
    ph2 = (np.kron(e[0], e[0]) + np.kron(e[1], e[1])) / np.sqrt(2)
    k = lambda s: kron(*[e[int(ch)] for ch in s])
    ghz = (k('000') + k('111')) / np.sqrt(2)
    F = {
        'onesite': ([k('000'), k('100')], [k('000'), k('100')]),
        'GHZ': ([k('000'), k('111')], [k('000'), k('111')]),
        'F2': ([kron(e[0], phi), kron(e[1], phi)], [kron(e[0], phi), kron(e[1], phi)]),
        'F1': ([kron(e[0], phi), kron(e[1], phi)], [k('001'), k('101')]),
        'recomb': ([k('000'), k('001')], [k('110'), k('111')]),
        'Bell': ([kron(ph2, e[0]), kron(psi, e[0])], [kron(psi, e[0]), kron(ph2, e[0])]),
        'BellSame': ([kron(ph2, e[0]), kron(psi, e[0])], [kron(ph2, e[0]), kron(psi, e[0])]),
        'F4': ([kron(e[0], phi), kron(e[1], phi)], [kron(e[0], phim), kron(e[1], phim)]),
        'F4psi': ([kron(e[0], phi), kron(e[1], phi)], [kron(e[0], psi), kron(e[1], psi)]),
        'GHZvs0': ([ghz, k('000')], [ghz, k('000')]),
    }
    return F

def families4(d=2):
    """structured frames at n=4 (one-site core with entangled spectators, GHZ_4, Bell, F2/F4 analogues)."""
    e = np.eye(d, dtype=complex)
    k = lambda s: kron(*[e[int(ch)] for ch in s])
    ph = (np.kron(e[0], e[0]) + np.kron(e[1], e[1])) / np.sqrt(2); pm = (np.kron(e[0], e[0]) - np.kron(e[1], e[1])) / np.sqrt(2)
    ps = (np.kron(e[0], e[1]) + np.kron(e[1], e[0])) / np.sqrt(2)
    g3 = (k('000') + k('111')) / np.sqrt(2); g3m = (k('000') - k('111')) / np.sqrt(2)
    w3 = (k('001') + k('010') + k('100')) / np.sqrt(3)
    F = {
        'onesite': ([k('0000'), k('1000')], [k('0000'), k('1000')]),
        'GHZ4': ([k('0000'), k('1111')], [k('0000'), k('1111')]),
        'F4a': ([kron(e[0], ph, e[0]), kron(e[1], ph, e[0])], [kron(e[0], pm, e[0]), kron(e[1], pm, e[0])]),
        'F4g': ([kron(e[0], g3), kron(e[1], g3)], [kron(e[0], g3m), kron(e[1], g3m)]),
        'F2g': ([kron(e[0], g3), kron(e[1], g3)], [kron(e[0], g3), kron(e[1], g3)]),
        'F4w': ([kron(e[0], w3), kron(e[1], w3)], [kron(e[0], g3), kron(e[1], g3)]),
        'F2b': ([kron(e[0], ph, e[0]), kron(e[1], ph, e[0])], [kron(e[0], ph, e[0]), kron(e[1], ph, e[0])]),
        'Fbb': ([kron(e[0], e[0], ph), kron(e[1], e[0], ph)], [kron(e[0], ph, e[0]), kron(e[1], ph, e[0])]),
        'Bell': ([kron(ph, e[0], e[0]), kron(ps, e[0], e[0])], [kron(ps, e[0], e[0]), kron(ph, e[0], e[0])]),
        'GHZ3x': ([kron(k('000'), e[0]), kron(k('111'), e[0])], [kron(k('000'), e[0]), kron(k('111'), e[0])]),
    }
    return F
