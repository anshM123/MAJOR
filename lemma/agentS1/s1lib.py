"""agentS1 library: three-state spectator inequality (S1) quantities.
Conventions (agentTWB/agentSLT/agentOVR): m spectator sites, local dim d, subsets as bitmasks (bit j <-> site j).
  x_R(X,Y) = Tr rho^X_R rho^Y_R ; pattern law of X(x)Y: walsh(x)  (= <XY|Pi_E|XY>)
  y_R      = <phi chi0|F_R|phi chi1> = Tr[rho^phi_R Tr_{R^c}|chi1><chi0|]  ; c_T = walsh(y) = <phi chi0|Pi_T|phi chi1>
  s = law(phi,phi) (even E only), nu = law(chi0,chi1), q^k = law(phi,chi_k)
  e_k = <phi chi_k|G-1|phi chi_k> = sum_T q^k_T (lam^|T| - 1),  lam = 1+2t, kappa = (1-t)/t
  B_nu = sum_{E even} t^|E| sqrt(s_E nu_E)
  (S1): |<chi0|chi1>| <= B_nu + kappa sqrt(e0 e1)     gap := LHS - RHS  (must be <= 0)
"""
import numpy as np
try:
    import torch
    torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
except Exception:
    torch = None

def popcount(m):
    return np.array([bin(R).count('1') for R in range(1 << m)])

def perm_for(R, m):
    inR = [j for j in range(m) if R >> j & 1]; out = [j for j in range(m) if not R >> j & 1]
    return inR + out, len(inR)

def _is_t(X):
    return torch is not None and isinstance(X, torch.Tensor)

def mats(X, m, d):
    """list over R of matrices M_R (d^|R| x d^{m-|R|}) with X = sum M_R[i,j] |i>_R |j>_{R^c}."""
    out = []
    for R in range(1 << m):
        p, r = perm_for(R, m)
        if _is_t(X):
            out.append(X.permute(*p).reshape(d ** r, -1))
        else:
            out.append(np.transpose(X, p).reshape(d ** r, -1))
    return out

def xR(MX, MY):
    """x_R = Tr rho^X_R rho^Y_R = || MX^dag MY ||_F^2."""
    if _is_t(MX[0]):
        return torch.stack([((A.conj().T @ B).abs() ** 2).sum() for A, B in zip(MX, MY)])
    return np.array([np.sum(np.abs(A.conj().T @ B) ** 2) for A, B in zip(MX, MY)])

def yR(MP, M0, M1):
    """y_R = <phi chi0|F_R|phi chi1> = Tr[ rho^phi_R  (M1 M0^dag) ] , rho^phi_R = MP MP^dag."""
    if _is_t(MP[0]):
        return torch.stack([torch.trace((P @ P.conj().T) @ (B @ A.conj().T)) for P, A, B in zip(MP, M0, M1)])
    return np.array([np.trace((P @ P.conj().T) @ (B @ A.conj().T)) for P, A, B in zip(MP, M0, M1)])

def walsh(v, m):
    """out_E = 2^-m sum_R (-1)^{|R&E|} v_R (numpy or torch, real or complex)."""
    w = v.reshape((2,) * m)
    if _is_t(v):
        H = torch.tensor([[1., 1.], [1., -1.]], dtype=v.dtype) / 2
        for j in range(m):
            w = torch.tensordot(H, w, dims=([1], [j])).movedim(0, j)
        return w.reshape(-1)
    H = np.array([[1., 1.], [1., -1.]]) / 2
    for j in range(m):
        w = np.moveaxis(np.tensordot(H, w, axes=([1], [j])), 0, j)
    return w.reshape(-1)

def quantities(phi, chi0, chi1, m, d, t):
    """all S1 quantities. inputs: arrays of shape (d,)*m (unit)."""
    T = _is_t(phi)
    MP, M0, M1 = mats(phi, m, d), mats(chi0, m, d), mats(chi1, m, d)
    pc = popcount(m); lam = 1 + 2 * t; kap = (1 - t) / t
    xs = xR(MP, MP); x0 = xR(MP, M0); x1 = xR(MP, M1); xn = xR(M0, M1); x00 = xR(M0, M0); x11 = xR(M1, M1)
    y = yR(MP, M0, M1)
    s, q0, q1, nu = walsh(xs, m), walsh(x0, m), walsh(x1, m), walsh(xn, m)
    sc0, sc1 = walsh(x00, m), walsh(x11, m)
    c = walsh(y, m)
    hT = np.array([lam ** k - 1 for k in pc]); ev = np.array([t ** k if k % 2 == 0 else 0. for k in pc])
    if T:
        hT, ev = torch.tensor(hT), torch.tensor(ev)
        o = torch.vdot(chi0.reshape(-1), chi1.reshape(-1))
        sq = lambda a, b: torch.sqrt(torch.clamp(a, min=0) * torch.clamp(b, min=0) + 1e-300)
        ab = torch.abs
    else:
        o = np.vdot(chi0.reshape(-1), chi1.reshape(-1))
        sq = lambda a, b: np.sqrt(np.clip(a, 0, None) * np.clip(b, 0, None))
        ab = np.abs
    e0 = (hT * q0).sum(); e1 = (hT * q1).sum()
    Bnu = (ev * sq(s, nu)).sum()
    gap = ab(o) - Bnu - kap * sq(e0, e1)
    return dict(s=s, q0=q0, q1=q1, nu=nu, sc0=sc0, sc1=sc1, c=c, o=o, e0=e0, e1=e1, Bnu=Bnu, gap=gap,
                xs=xs, x0=x0, x1=x1, xn=xn, x00=x00, x11=x11, y=y, kap=kap, lam=lam, pc=pc)

# ---------- states ----------
def ket(digits, d=2):
    v = np.zeros(d ** len(digits), dtype=complex); v[int(''.join(map(str, digits)), d)] = 1; return v

def zeros(m, d=2):
    return ket([0] * m, d)

def wst(m, d=2):
    v = sum(ket([0] * j + [1] + [0] * (m - 1 - j), d) for j in range(m)); return v / np.linalg.norm(v)

def dicke(m, k, d=2):
    import itertools
    v = np.zeros(d ** m, dtype=complex)
    for S in itertools.combinations(range(m), k):
        v += ket([1 if j in S else 0 for j in range(m)], d)
    return v / np.linalg.norm(v)

def ghz(m, d=2, sign=1):
    return (ket([0] * m, d) + sign * ket([1] * m, d)) / np.sqrt(2)

def bellprod(m, d=2, which=0):
    """Bell pairs on sites (0,1),(2,3),...; odd leftover site in |0>. which: 0 Phi+, 1 Psi+, 2 Psi- """
    b = {0: (ket([0, 0], d) + ket([1, 1], d)), 1: (ket([0, 1], d) + ket([1, 0], d)), 2: (ket([0, 1], d) - ket([1, 0], d))}[which] / np.sqrt(2)
    v = np.ones(1, dtype=complex)
    for k in range(m // 2):
        v = np.kron(v, b)
    if m % 2:
        v = np.kron(v, ket([0], d))
    return v

def randstate(m, d, rng, real=False):
    v = rng.standard_normal(d ** m) + (0 if real else 1j * rng.standard_normal(d ** m))
    return v / np.linalg.norm(v)

def randprod(m, d, rng):
    v = np.ones(1, dtype=complex)
    for _ in range(m):
        v = np.kron(v, randstate(1, d, rng))
    return v

def ev(phi, chi0, chi1, m, d, t):
    sh = (d,) * m
    return quantities(np.asarray(phi).reshape(sh), np.asarray(chi0).reshape(sh), np.asarray(chi1).reshape(sh), m, d, t)

# ---------- helpers for the proof checks ----------
def self_s0(v, m, d):
    """s_empty of the normalized vector v: 2^-m sum_R Tr rho_R^2."""
    v = np.asarray(v, dtype=complex).reshape((d,) * m); v = v / np.linalg.norm(v)
    M = mats(v, m, d); return float(np.mean(xR(M, M)))

def energy(phi, chi, m, d, t):
    """e(phi, chi) = <phi chi|G - 1|phi chi>, unit-normalized inputs."""
    phi = np.asarray(phi, dtype=complex).reshape((d,) * m); chi = np.asarray(chi, dtype=complex).reshape((d,) * m)
    phi = phi / np.linalg.norm(phi); chi = chi / np.linalg.norm(chi)
    x = xR(mats(phi, m, d), mats(chi, m, d)); pc = popcount(m)
    return float(np.dot([(1 + t) ** (m - k) * (-t) ** k for k in pc], x) - 1)

def doubled(a, b, m, d):
    """a (x) b as a tensor of shape (d,)*m (copy 1) + (d,)*m (copy 2)."""
    return np.multiply.outer(np.asarray(a).reshape((d,) * m), np.asarray(b).reshape((d,) * m))

def F_R(T, R, m):
    """swap copy 1 and copy 2 on the sites in bitmask R."""
    perm = list(range(2 * m))
    for j in range(m):
        if R >> j & 1:
            perm[j], perm[m + j] = m + j, j
    return np.transpose(T, perm)

def Pi_empty(T, m):
    return sum(F_R(T, R, m) for R in range(1 << m)) / 2 ** m

def G_op(T, m, t):
    """G = prod_j (1 + 2t P^a_j) = prod_j ((1+t) - t F_j) on a doubled tensor."""
    for j in range(m):
        T = (1 + t) * T - t * F_R(T, 1 << j, m)
    return T
