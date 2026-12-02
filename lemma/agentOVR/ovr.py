"""agentOVR library: the operator-valued pattern law Q_T = (U(x)V)^dag Pi_T (U(x)V) for orthonormal 2-frames.

Conventions (agentTWB/twb.py, agentTWB/PROOF.md):
  F_R swaps the two copies on sites R; Pi_T = prod_{j in T} P^a_j prod_{j notin T} P^s_j = 2^-n sum_R (-1)^{|R cap T|} F_R
  f_R[(k,l),(k',l')] = <u_k v_l|F_R|u_k' v_l'>        (4x4, from twb.fvals)
  Q_T = 2^-n sum_R (-1)^{|R cap T|} f_R                (POVM on C^2 (x) C^2)
  sigma^U_K = (D^K_U)^2 = 2 <u0 u1|Pi_K|u0 u1>  (law on odd K, sums to 1)
  B_t = sum_{K odd} t^{|K|-1} sqrt(sigma^U_K sigma^V_K)
  A(t) = sum_T (lam^{|T|} - 1) Q_T,  lam = 1 + 2t     ( = sum_{S != 0} t^{|S|} P_S )
  AH_tw(t):  g(A) >= -2 t B_t ;  'excess' := -g(A)/(2t) - B_t  (must be <= 0); equals agentTWB AH excess.
Subsets T are indexed by bitmask (bit j <-> site j).
"""
import os, sys, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'agentTWB'))
import numpy as np, torch
import twb  # noqa: E402
torch.set_default_dtype(torch.float64)
CT = torch.complex128
sy = np.array([[0, -1j], [1j, 0]]); J = np.kron(sy, sy)


def popcount(n):
    return np.array([bin(T).count('1') for T in range(1 << n)])


def tup2mask(S):
    return sum(1 << j for j in S)


def walsh_np(v, n):
    """out[T] = sum_R (-1)^{|R & T|} v[R]  for v of shape (2^n, ...)."""
    v = np.array(v, dtype=complex)
    sh = v.shape[1:]
    w = v.reshape((2,) * n + sh)
    # axis order: reshape of bitmask index puts bit (n-1-ax) on axis ax; transform is symmetric in axes
    for ax in range(n):
        a0 = np.take(w, 0, axis=ax); a1 = np.take(w, 1, axis=ax)
        w = np.stack([a0 + a1, a0 - a1], axis=ax)
    return w.reshape((1 << n,) + sh)


def walsh_t(v, n):
    sh = v.shape[1:]
    w = v.reshape((2,) * n + tuple(sh))
    for ax in range(n):
        a0 = w.select(ax, 0); a1 = w.select(ax, 1)
        w = torch.stack([a0 + a1, a0 - a1], dim=ax)
    return w.reshape((1 << n,) + tuple(sh))


def raw(U, V, n):
    """torch: f (2^n,4,4) complex, tU, tV (2^n,) real, indexed by bitmask R."""
    fUV, tU, tV = twb.fvals(U, V, n)
    f = torch.stack([fUV[tuple(j for j in range(n) if R >> j & 1)] for R in range(1 << n)])
    a = torch.stack([tU[tuple(j for j in range(n) if R >> j & 1)] for R in range(1 << n)])
    b = torch.stack([tV[tuple(j for j in range(n) if R >> j & 1)] for R in range(1 << n)])
    return f, a, b


def law_t(U, V, n):
    """torch: Q (2^n,4,4), sigU, sigV (2^n,) [zero on even K]."""
    f, a, b = raw(U, V, n)
    Q = walsh_t(f, n) / 2 ** n
    pc = torch.tensor(popcount(n))
    odd = (pc % 2 == 1).to(torch.float64)
    sU = 2 * walsh_t(a.to(CT), n).real / 2 ** n * odd
    sV = 2 * walsh_t(b.to(CT), n).real / 2 ** n * odd
    return Q, sU, sV


def law_np(u0, u1, v0, v1, n, d):
    U, V = twb.frame_np(u0, u1, v0, v1, n, d)
    Q, sU, sV = law_t(U, V, n)
    return Q.numpy(), sU.numpy(), sV.numpy()


def gval(P):
    return twb.gval(P)


def gt(P):
    return twb.gtorch(P)


def conc(P):
    """Wootters concurrence (unnormalised, homogeneous): max(0, -g)."""
    return max(0.0, -gval(P))


def Aop(Q, n, t):
    lam = 1 + 2 * t
    w = lam ** popcount(n) - 1.0
    if torch.is_tensor(Q):
        return (torch.tensor(w, dtype=CT)[:, None, None] * Q).sum(0)
    return (w[:, None, None] * Q).sum(0)


def Bt(sU, sV, n, t):
    pc = popcount(n)
    w = np.where(pc % 2 == 1, t ** (pc - 1.0), 0.0)
    if torch.is_tensor(sU):
        return (torch.tensor(w) * torch.sqrt(torch.clamp(sU, min=0) * torch.clamp(sV, min=0) + 1e-300)).sum()
    return float(np.sum(w * np.sqrt(np.clip(sU, 0, None) * np.clip(sV, 0, None))))


def ah_excess_np(Q, sU, sV, n, t):
    return -gval(Aop(Q, n, t)) / (2 * t) - Bt(sU, sV, n, t)


# ---------------- families (d = 2; embed for d = 3) ----------------
sys.path.insert(0, os.path.join(HERE, '..', 'agentTWB'))
from fams import families, kron, ket, ghz, wst, zeros, core1  # noqa: E402


def embed(x, n, d):
    if d == 2: return np.asarray(x, dtype=complex)
    out = np.zeros((d,) * n, dtype=complex); out[(slice(0, 2),) * n] = np.asarray(x).reshape((2,) * n)
    return out.reshape(-1)


def all_families(n, d=2):
    F = dict(families(n))
    out = {}
    for k, v in F.items():
        out[k] = tuple(embed(x, n, d) for x in v)
    return out


def rand_frame(n, d, rng):
    z = rng.standard_normal((4, d ** n)) + 1j * rng.standard_normal((4, d ** n))
    return tuple(z)


def unpack(x, n, d):
    D = d ** n
    z = (x[:4 * D] + 1j * x[4 * D:]).reshape(4, D)
    return tuple(z)
