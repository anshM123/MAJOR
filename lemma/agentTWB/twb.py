"""agentTWB library: CGSL_n quantities for general n via reduced operators (no D^2 x D^2 matrices).
Conventions as agentAH3 / agentCG3 / agentT23:
  F_R swaps copies on sites R;  L_S = prod_{j in S}(1-F_j) = sum_{R subset S} (-1)^{|R|} F_R
  P_S[(k,l),(k',l')] = <u_k v_l|L_S|u_k' v_l'>     g(P) = r2+r3+r4-r1 (signed Wootters concurrence)
  Pi_K = prod_{j in K} P^a_j prod_{j notin K} P^s_j = 2^-n sum_R (-1)^{|R cap K|} F_R
  (D^K_X)^2 = 2<x0 x1|Pi_K|x0 x1>, K odd ;  <x0 x1|F_R|x0 x1> = Tr(rho0_R rho1_R)
Budget  B_t = sum_{K odd} t^{|K|-1} D^K_U D^K_V  (<= sum_K D^K_U D^K_V <= D_U D_V by Cauchy-Schwarz).
Forms (normalised orthonormal frames, D_U = D_V = 1):
  CGSL :  sum_S t^{|S|-1} g(P_S)        >= -2 B
  AH   :  g( sum_S t^{|S|-1} P_S )      >= -2 B   (single shared M; weaker, since g superadditive)
  SEP  :  sum_S t^{|S|-1} delta_S        <=  B,   delta_S = |zeta_S| - sqrt(E0 E1)
"""
import itertools, numpy as np, torch
torch.set_default_dtype(torch.float64)
torch.set_num_threads(1)
CT = torch.complex128
sy = np.array([[0, -1j], [1j, 0]]); Jnp = np.kron(sy, sy); Jt = torch.tensor(Jnp, dtype=CT)
LET = 'abcdefghij'

def subsets(n):
    return [S for r in range(n + 1) for S in itertools.combinations(range(n), r)]

def nonempty(n):
    return [S for S in subsets(n) if S]

def marg(X, Y, R, n):
    """out[k',k] = Tr_{R^c} |x_k'><y_k|  as (2,2,dR,dR); X,Y torch (2,d,..,d)."""
    xs = 'p' + LET[:n]
    ys = 'q' + ''.join(LET[j].upper() if j in R else LET[j] for j in range(n))
    out = 'pq' + ''.join(LET[j] for j in R) + ''.join(LET[j].upper() for j in R)
    M = torch.einsum(f'{xs},{ys}->{out}', X, Y.conj())
    dR = int(np.prod([X.shape[1 + j] for j in R])) if R else 1
    return M.reshape(2, 2, dR, dR)

def fvals(U, V, n):
    """f_R[k,l,k',l'] = <u_k v_l|F_R|u_k' v_l'> as 4x4 ((k,l),(k',l')), for all R; also Tr(rho0 rho1) data for U,V."""
    fUV, tU, tV = {}, {}, {}
    for R in subsets(n):
        MU = marg(U, U, R, n)   # MU[k',k] = Tr_{R^c}|u_k'><u_k| on R
        MV = marg(V, V, R, n)
        # <u_k v_l|F_R|u_k' v_l'> = Tr[ MU[k',k]_{as op on R}  . MV[l',l] ]  with indices swapped on R
        # = sum_{a,c} MU[k',k][a,c] MV[l',l][c,a]
        fUV[R] = torch.einsum('xkac,ylca->klxy', MU, MV).reshape(4, 4)
        # <x0 x1|F_R|x0 x1> = Tr(rho0_R rho1_R) = sum MU[0,0][a,c] MU[1,1][c,a]
        tU[R] = torch.real(torch.einsum('ac,ca->', MU[0, 0], MU[1, 1]))
        tV[R] = torch.real(torch.einsum('ac,ca->', MV[0, 0], MV[1, 1]))
    return fUV, tU, tV

def Pmats(fUV, n):
    P = {}
    for S in subsets(n):
        acc = 0
        for R in subsets(n):
            if set(R) <= set(S): acc = acc + (-1) ** len(R) * fUV[R]
        P[S] = acc
    return P

def Dsq(tX, n):
    """(D^K)^2 for odd K."""
    out = {}
    for K in subsets(n):
        if len(K) % 2 == 1:
            out[K] = 2 * 2.0 ** (-n) * sum((-1) ** len(set(R) & set(K)) * tX[R] for R in subsets(n))
    return out

def gtorch(P):
    P = (P + P.conj().T) / 2
    w, Q = torch.linalg.eigh(P)
    sq = Q @ torch.diag(torch.sqrt(torch.clamp(w, min=0)).to(CT)) @ Q.conj().T
    R = sq @ Jt @ P.conj() @ Jt @ sq
    ev = torch.linalg.eigvalsh((R + R.conj().T) / 2)
    r = torch.sqrt(torch.clamp(ev, min=1e-30)).flip(0)
    return r[1] + r[2] + r[3] - r[0]

def gbatch(P):
    """batched signed concurrence, P: (b,4,4)."""
    P = (P + P.conj().transpose(-1, -2)) / 2
    w, Q = torch.linalg.eigh(P)
    sq = Q @ torch.diag_embed(torch.sqrt(torch.clamp(w, min=0)).to(CT)) @ Q.conj().transpose(-1, -2)
    R = sq @ Jt @ P.conj() @ Jt @ sq
    ev = torch.linalg.eigvalsh((R + R.conj().transpose(-1, -2)) / 2)
    r = torch.sqrt(torch.clamp(ev, min=1e-30)).flip(-1)
    return r[:, 1] + r[:, 2] + r[:, 3] - r[:, 0]

def gval(P):
    P = P.detach().numpy() if torch.is_tensor(P) else P
    P = (P + P.conj().T) / 2
    w, Q = np.linalg.eigh(P)
    sq = Q @ np.diag(np.sqrt(np.clip(w, 0, None))) @ Q.conj().T
    R = sq @ Jnp @ P.conj() @ Jnp @ sq
    r = np.sort(np.sqrt(np.clip(np.linalg.eigvalsh((R + R.conj().T) / 2), 0, None)))[::-1]
    return r[1] + r[2] + r[3] - r[0]

def sqp(x): return torch.sqrt(torch.clamp(x, min=1e-300))

def orth2(a, b):
    a = a / torch.linalg.norm(a); b = b - torch.vdot(a, b) * a
    return a, b / torch.linalg.norm(b)

def frame_t(p, n, d):
    D = d ** n; z = torch.complex(p[:4 * D], p[4 * D:8 * D]).reshape(4, D)
    u0, u1 = orth2(z[0], z[1]); v0, v1 = orth2(z[2], z[3]); sh = (d,) * n
    return torch.stack([u0, u1]).reshape((2,) + sh), torch.stack([v0, v1]).reshape((2,) + sh)

def frame_np(u0, u1, v0, v1, n, d):
    t = lambda a: torch.tensor(np.asarray(a, dtype=complex).reshape(-1), dtype=CT)
    a, b = orth2(t(u0), t(u1)); c, e = orth2(t(v0), t(v1)); sh = (d,) * n
    return torch.stack([a, b]).reshape((2,) + sh), torch.stack([c, e]).reshape((2,) + sh)

def pack(u0, u1, v0, v1):
    z = np.stack([np.asarray(x, dtype=complex).reshape(-1) for x in (u0, u1, v0, v1)])
    return np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)])

def coefs(t, n, kind='tw'):
    """budget coefficient per odd |K|:  'tw' t^{|K|-1};  'site' only |K|=1;  'DK' all 1."""
    if kind == 'tw': return {k: t ** (k - 1) for k in range(1, n + 1, 2)}
    if kind == 'site': return {1: 1.0}
    if kind == 'DK': return {k: 1.0 for k in range(1, n + 1, 2)}
    if isinstance(kind, dict): return kind
    raise ValueError(kind)

def idx(S, n):
    return tuple(1 if j in S else 0 for j in range(n))

def fast(U, V, n):
    """P_S for all S and (D^K)^2 for U,V via butterfly transforms (n 2^n instead of 3^n / 4^n)."""
    fUV, tU, tV = fvals(U, V, n)
    sh = (2,) * n
    A = torch.stack([fUV[S] for S in sorted(fUV, key=lambda S: idx(S, n))]).reshape(sh + (4, 4))
    TU = torch.stack([tU[S] for S in sorted(tU, key=lambda S: idx(S, n))]).reshape(sh)
    TV = torch.stack([tV[S] for S in sorted(tV, key=lambda S: idx(S, n))]).reshape(sh)
    for j in range(n):
        a0, a1 = A.select(j, 0), A.select(j, 1); A = torch.stack([a0, a0 - a1], dim=j)
        for nm in ('TU', 'TV'):
            X = TU if nm == 'TU' else TV
            x0, x1 = X.select(j, 0), X.select(j, 1); X = torch.stack([x0 + x1, x0 - x1], dim=j)
            if nm == 'TU': TU = X
            else: TV = X
    P = {S: A[idx(S, n)] for S in subsets(n)}
    DU = {K: 2.0 ** (1 - n) * TU[idx(K, n)] for K in subsets(n) if len(K) % 2 == 1}
    DV = {K: 2.0 ** (1 - n) * TV[idx(K, n)] for K in subsets(n) if len(K) % 2 == 1}
    return P, DU, DV

def quantities(U, V, n, t, form='CGSL', kind='tw', w=None):
    """returns (lhs, budget) with the statement  lhs >= -2 budget  (CGSL/AH)  or  lhs <= budget (SEP)."""
    P, DU, DV = fast(U, V, n)
    if w is None: w = {S: t ** (len(S) - 1) for S in nonempty(n)}
    if form == 'CGSL':
        Ss = [S for S in w if w[S] != 0]
        gs = gbatch(torch.stack([P[S] for S in Ss]))
        lhs = (torch.tensor([w[S] for S in Ss]) * gs).sum()
    elif form == 'AH':
        lhs = gtorch(sum(w[S] * P[S] for S in w))
    elif form == 'SEP':
        # zeta = <u0 v1|L|u1 v0> -> P[(0,1),(1,0)] = P[1,2]; E0 = P[0,0], E1 = P[3,3]
        lhs = sum(w[S] * (torch.abs(P[S][1, 2]) - sqp(torch.real(P[S][0, 0]) * torch.real(P[S][3, 3]))) for S in w)
    c = coefs(t, n, kind)
    B = sum(c.get(len(K), 0.0) * sqp(DU[K]) * sqp(DV[K]) for K in DU)
    return lhs, B

def excess(U, V, n, t, form='CGSL', kind='tw', w=None):
    """normalised excess; statement valid iff excess <= 0."""
    lhs, B = quantities(U, V, n, t, form, kind, w)
    if form == 'SEP': return lhs - B
    return -lhs / 2 - B

def kron(*a):
    out = np.array([1.0 + 0j])
    for x in a: out = np.kron(out, np.asarray(x, dtype=complex))
    return out

def ket(s, d=2):
    v = np.zeros(d ** len(s), dtype=complex); v[int(s, d)] = 1; return v
