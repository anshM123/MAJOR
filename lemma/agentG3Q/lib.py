"""Lean numpy library for G3 (n=3, d=2).
Frames U=(u0,u1), V=(v0,v1) in (C^2)^{x3}, arrays shape (2,8).
Two-copy space H_u (x) H_v, index (hu, hv), hu,hv in 0..7, site j bit = (h >> (2-j)) & 1.
L_S = prod_{j in S}(I - F_j);  P_S = (U(x)V)^dag L_S (U(x)V)  (4x4, index (k,l)).
g(P) = r2+r3+r4-r1 (signed Wootters).  G3 <=> sum_{S subset [3]} g(P_S) >= 0 (P_empty = I for ON frames).
"""
import itertools, numpy as np
n = 3; D = 8
sy = np.array([[0, -1j], [1j, 0]]); J = np.kron(sy, sy)
SUBS = [S for r in range(4) for S in itertools.combinations(range(3), r)]
NONEMPTY = SUBS[1:]

def bit(h, j):
    return (h >> (2 - j)) & 1

def swap_site(j):
    F = np.zeros((64, 64))
    for hu in range(8):
        for hv in range(8):
            bu, bv = bit(hu, j), bit(hv, j)
            hu2 = hu ^ ((bu ^ bv) << (2 - j)); hv2 = hv ^ ((bu ^ bv) << (2 - j))
            F[hu2 * 8 + hv2, hu * 8 + hv] = 1
    return F

FS = [swap_site(j) for j in range(3)]
I64 = np.eye(64)
LS = {}
for S in SUBS:
    L = I64.copy()
    for j in S:
        L = L @ (I64 - FS[j])
    LS[S] = L
# antisym projector per site pattern
def Pi_pattern(T):
    """prod_{j in T} Pi^-_j prod_{j not in T} Pi^+_j"""
    M = I64.copy()
    for j in range(3):
        M = M @ ((I64 - FS[j]) / 2 if j in T else (I64 + FS[j]) / 2)
    return M

def orth(a, b):
    a = a / np.linalg.norm(a); b = b - np.vdot(a, b) * a
    return np.array([a, b / np.linalg.norm(b)])

def rand_frame(rng, real=False):
    z = rng.standard_normal((4, 8)) + (0 if real else 1j * rng.standard_normal((4, 8)))
    return orth(z[0], z[1]), orth(z[2], z[3])

def AUV(U, V):
    # columns (k,l) -> u_k (x) v_l in 64-dim
    return np.array([np.kron(U[k], V[l]) for k in range(2) for l in range(2)]).T

def Pmats(U, V):
    A = AUV(U, V)
    return {S: A.conj().T @ LS[S] @ A for S in SUBS}

def rvals(P):
    P = (P + P.conj().T) / 2
    w, Q = np.linalg.eigh(P)
    sq = Q @ np.diag(np.sqrt(np.clip(w, 0, None))) @ Q.conj().T
    R = sq @ J @ P.conj() @ J @ sq
    return np.sort(np.sqrt(np.clip(np.linalg.eigvalsh((R + R.conj().T) / 2), 0, None)))[::-1]

def g(P):
    r = rvals(P); return r[1] + r[2] + r[3] - r[0]

def gall(U, V):
    P = Pmats(U, V)
    return {S: g(P[S]) for S in SUBS}

def G3(U, V):
    return sum(gall(U, V).values())

def ket(s):
    v = np.zeros(2 ** len(s)); v[int(s, 2)] = 1; return v

def kron(*a):
    out = np.array([1.0])
    for x in a: out = np.kron(out, x)
    return out

e = np.eye(2); phi = (kron(e[0], e[0]) + kron(e[1], e[1])) / np.sqrt(2)
psip = (kron(e[0], e[1]) + kron(e[1], e[0])) / np.sqrt(2)
FAMS = {
    'onesite': (ket('000'), ket('100'), ket('000'), ket('100')),
    'GHZ': (ket('000'), ket('111'), ket('000'), ket('111')),
    'F2': (kron(e[0], phi), kron(e[1], phi), kron(e[0], phi), kron(e[1], phi)),
    'F1': (kron(e[0], phi), kron(e[1], phi), kron(e[0], e[0], e[1]), kron(e[1], e[0], e[1])),
    'recomb': (ket('000'), ket('001'), ket('110'), ket('111')),
    'Bell': (kron(phi, e[0]), kron(psip, e[0]), kron(psip, e[0]), kron(phi, e[0])),
}

def fam(name):
    a, b, c, d = FAMS[name]
    return orth(a.astype(complex), b.astype(complex)), orth(c.astype(complex), d.astype(complex))

def lu(U, V, rng):
    """random local unitary on each site, applied to both frames (G3 invariant?) and
    random U(2) mixing of the frame vectors"""
    def haar(rng):
        z = rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))
        q, r = np.linalg.qr(z); return q * (np.diag(r) / abs(np.diag(r)))
    W = kron(*[haar(rng) for _ in range(3)]) if False else np.kron(np.kron(haar(rng), haar(rng)), haar(rng))
    return (haar(rng) @ (U @ W.T)), (haar(rng) @ (V @ W.T))
