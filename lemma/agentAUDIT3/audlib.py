"""Independent re-implementation (agentAUDIT3) of the objects of the SV/AH route.
Nothing is imported from other agents.  Conventions follow agentTWB/agentOVR PROOF.md:
  two-copy vectors x(x)y live in (C^d)^{(x)n} (x) (C^d)^{(x)n}; F_j swaps copy-1 site j with copy-2 site j;
  P^s/a_j = (1 +- F_j)/2; Pi_T = prod_{j in T} P^a_j prod_{j notin T} P^s_j; L_S = prod_{j in S}(1 - F_j).
  Frames: U=(u0,u1), V=(v0,v1); 4x4 matrices indexed (k,l) -> 2k+l, entries <u_k v_l| . |u_k' v_l'>.
"""
import numpy as np
from itertools import product as iprod

SY = np.array([[0, -1j], [1j, 0]])
YY = np.kron(SY, SY)


def rnd_vec(d, n, rng, real=False):
    v = rng.normal(size=d ** n) + (0 if real else 1j * rng.normal(size=d ** n))
    return v / np.linalg.norm(v)


def rnd_frame(d, n, rng):
    M = rng.normal(size=(d ** n, 2)) + 1j * rng.normal(size=(d ** n, 2))
    Q, _ = np.linalg.qr(M)
    return Q[:, 0].copy(), Q[:, 1].copy()


def kron_all(vs):
    out = np.array([1.0 + 0j])
    for v in vs:
        out = np.kron(out, v)
    return out


# ---------- two-copy machinery -------------------------------------------------
def two_copy(x, y, d, n):
    return np.multiply.outer(x.reshape((d,) * n), y.reshape((d,) * n))  # axes 0..n-1 copy1, n..2n-1 copy2


def swapF(X, j, n, off=0):
    return np.swapaxes(X, off + j, off + n + j)


def pattern_grams(vecs, d, n):
    """vecs: list of two-copy tensors shape (d,)*2n.  Returns G[mask] (B x B), G[T]_{ab} = <X_a|Pi_T|X_b>.
    bit j of mask set <=> j in T."""
    B = len(vecs)
    Y = np.stack(vecs)  # (B,)+(d,)*2n
    G = np.zeros((2 ** n, B, B), dtype=complex)

    def rec(Y, j, mask):
        if j == n:
            Yf = Y.reshape(B, -1)
            G[mask] = Yf.conj() @ Yf.T
            return
        S = swapF(Y, j, n, off=1)
        rec(0.5 * (Y + S), j + 1, mask)
        rec(0.5 * (Y - S), j + 1, mask | (1 << j))

    rec(Y, 0, 0)
    return G


def popcount(m):
    return bin(m).count("1")


def law(x, y, d, n):
    """q_T = <xy|Pi_T|xy> as real array over masks"""
    G = pattern_grams([two_copy(x, y, d, n)], d, n)
    return G[:, 0, 0].real


def LS_apply(X, S_mask, n, off=0):
    for j in range(n):
        if S_mask >> j & 1:
            X = X - swapF(X, j, n, off)
    return X


def frame_vecs(U, V, d, n):
    return [two_copy(U[k], V[l], d, n) for k in range(2) for l in range(2)]


def P_S_direct(U, V, d, n, S_mask):
    vs = frame_vecs(U, V, d, n)
    Ls = [LS_apply(v, S_mask, n) for v in vs]
    return np.array([[np.vdot(vs[a], Ls[b]) for b in range(4)] for a in range(4)])


def all_P_S(U, V, d, n):
    """P_S for all masks, via Q_T (P_S = 2^{|S|} sum_{T>=S} Q_T)."""
    Q = pattern_grams(frame_vecs(U, V, d, n), d, n)
    P = np.zeros_like(Q)
    for S in range(2 ** n):
        for T in range(2 ** n):
            if T & S == S:
                P[S] += Q[T]
        P[S] *= 2 ** popcount(S)
    return P, Q


def sigma_law(U, d, n):
    """sigma^U_K = 2<u0u1|Pi_K|u0u1> (odd K meaningful)"""
    return 2 * law(U[0], U[1], d, n)


def budget(U, V, d, n, t):
    sU, sV = sigma_law(U, d, n), sigma_law(V, d, n)
    B = 0.0
    for K in range(2 ** n):
        k = popcount(K)
        if k % 2 == 1:
            B += t ** (k - 1) * np.sqrt(max(sU[K], 0) * max(sV[K], 0))
    return B


# ---------- g --------------------------------------------------------------------
def psd_sqrt(P):
    w, Vv = np.linalg.eigh((P + P.conj().T) / 2)
    w = np.clip(w, 0, None)
    return (Vv * np.sqrt(w)) @ Vv.conj().T


def g_w(P):
    """signed Wootters: r2+r3+r4-r1, r = sqrt eig(sqrt P  P~ sqrt P), P~ = YY conj(P) YY"""
    P = (P + P.conj().T) / 2
    Pt = YY @ P.conj() @ YY
    s = psd_sqrt(P)
    ev = np.clip(np.linalg.eigvalsh(s @ Pt @ s), 0, None)
    r = np.sort(np.sqrt(ev))[::-1]
    return r[1] + r[2] + r[3] - r[0]


def PGamma(P):
    """(P^Gamma)_{(kl),(k'l')} = P_{(kl'),(k'l)}"""
    T = P.reshape(2, 2, 2, 2)  # k l k' l'
    return T.transpose(0, 3, 2, 1).reshape(4, 4)


def g_direct(P, rng, starts=30):
    """inf over det M = 1 of <vec M|P^Gamma|vec M> by optimisation (independent of Wootters)."""
    from scipy.optimize import minimize
    PG = PGamma(P)

    def val(x):
        N = (x[:4] + 1j * x[4:]).reshape(2, 2)
        dt = np.linalg.det(N)
        if abs(dt) < 1e-12:
            return 1e6
        M = N / np.sqrt(dt)
        m = M.reshape(4)
        return np.vdot(m, PG @ m).real

    best = np.inf
    for _ in range(starts):
        x0 = rng.normal(size=8)
        r = minimize(val, x0, method="BFGS")
        best = min(best, r.fun)
    return best


# ---------- AH_tw / CGSL_tw on a frame --------------------------------------------
def tw_quantities(U, V, d, n, t):
    P, Q = all_P_S(U, V, d, n)
    F = 0.0
    A = np.zeros((4, 4), dtype=complex)
    for S in range(1, 2 ** n):
        k = popcount(S)
        F += t ** (k - 1) * g_w(P[S])
        A += t ** k * P[S]
    B = budget(U, V, d, n, t)
    gA = g_w(A)
    return dict(F=F, gA=gA, B=B, cgsl_slack=F + 2 * B, ah_slack=gA / t + 2 * B, A=A, P=P, Q=Q)


# ---------- spectator quantities (SL_t) --------------------------------------------
def spectator(phi, chi, d, m, t):
    q = law(phi, chi, d, m)
    s = law(phi, phi, d, m)
    s2 = law(chi, chi, d, m)
    lam = 1 + 2 * t
    ks = np.array([popcount(T) for T in range(2 ** m)])
    e = float(np.sum(q * lam ** ks) - 1)
    Bspec = float(np.sum(t ** ks * np.sqrt(np.clip(s, 0, None) * np.clip(s2, 0, None))))
    return dict(q=q, s=s, s2=s2, e=e, Bspec=Bspec, ks=ks)


def e_direct(phi, chi, d, m, t):
    X = two_copy(phi, chi, d, m)
    e = 0.0
    for Q in range(1, 2 ** m):
        e += t ** popcount(Q) * np.vdot(X, LS_apply(X, Q, m)).real
    return e


def reduced(psi, d, n, keep):
    """reduced density matrix of pure psi on sites keep (sorted list)"""
    T = psi.reshape((d,) * n)
    rest = [j for j in range(n) if j not in keep]
    T = np.transpose(T, list(keep) + rest).reshape(d ** len(keep), -1)
    return T @ T.conj().T


# ---------- named states -------------------------------------------------------------
def basis(d, n, idx):
    v = np.zeros(d ** n, dtype=complex)
    v[np.ravel_multi_index(idx, (d,) * n)] = 1
    return v


def W_state(n, d=2):
    v = np.zeros(d ** n, dtype=complex)
    for j in range(n):
        idx = [0] * n
        idx[j] = 1
        v[np.ravel_multi_index(idx, (d,) * n)] = 1
    return v / np.linalg.norm(v)


def dicke(n, k, d=2):
    from itertools import combinations
    v = np.zeros(d ** n, dtype=complex)
    for c in combinations(range(n), k):
        idx = [0] * n
        for j in c:
            idx[j] = 1
        v[np.ravel_multi_index(idx, (d,) * n)] = 1
    return v / np.linalg.norm(v)


def ghz(n, d=2, sign=1):
    v = basis(d, n, [0] * n) + sign * basis(d, n, [1] * n)
    return v / np.linalg.norm(v)
