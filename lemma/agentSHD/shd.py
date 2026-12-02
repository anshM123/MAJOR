"""agentSHD library.  C = V V^dag (V: D x r, r = rank), sites (C^d)^{n}.
purity profile f[R] = Tr (Tr_{R^c} C)^2 for every subset R (bitmask, bit j <-> site j);
pattern law p[T] = Tr[Pi_T (C (x) C)] = 2^-n sum_R (-1)^{|R & T|} f[R]   (Walsh-Hadamard).
Everything in torch (complex128) so it can be differentiated."""
import itertools, math, numpy as np, torch
torch.set_default_dtype(torch.float64)
torch.set_num_threads(1)
CT = torch.complex128

def popc(x): return bin(x).count('1')

def purity_profile(V, n, d):
    """V: (d**n, r) complex torch.  returns real tensor f of length 2**n, f[R] = Tr (C_R)^2, C = V V^dag."""
    r = V.shape[1]
    X = V.reshape((d,) * n + (r,))
    out = []
    for R in range(2 ** n):
        keep = [j for j in range(n) if R >> j & 1]
        rest = [j for j in range(n) if not R >> j & 1]
        M = X.permute(keep + rest + [n]).reshape(d ** len(keep), d ** len(rest) * r)
        G = M @ M.conj().T if M.shape[0] <= M.shape[1] else M.conj().T @ M
        out.append((G.abs() ** 2).sum())
    return torch.stack(out)

def walsh(f, n):
    """p[T] = 2^-n sum_R (-1)^{|R&T|} f[R]  (fast WHT)."""
    h = f.clone()
    m = 1
    while m < 2 ** n:
        h = h.reshape(-1, 2, m)
        h = torch.stack([h[:, 0] + h[:, 1], h[:, 0] - h[:, 1]], 1).reshape(-1)
        m *= 2
    return h / 2 ** n

def pattern(V, n, d):
    return walsh(purity_profile(V, n, d), n)

def agg(p, n):
    """P_k = sum_{|T|=k} p_T."""
    P = [0.0] * (n + 1)
    for T in range(2 ** n): P[popc(T)] = P[popc(T)] + p[T]
    return torch.stack([torch.as_tensor(x) for x in P])

def c_T2(k, t):
    return (-1) ** k * ((1 + 2 * t) ** k - 1) + (2 * t ** k if k % 2 else 0)

def c_T1(k, t=2 / 3):
    return (-1) ** k * ((1 + 2 * t) ** k - 1) + (2 * t if k % 2 else 0)

def frame(z, n, d, r=2):
    """orthonormalise r random columns (QR)."""
    Q, _ = torch.linalg.qr(z.reshape(d ** n, r))
    return Q

def svals(V):
    return torch.linalg.svdvals(V) ** 2   # eigenvalues of C = V V^dag

# ---------- families (return orthonormal u0,u1 as columns) -------------
def ket(bits, d, n):
    v = torch.zeros(d ** n, dtype=CT); idx = 0
    for b in bits: idx = idx * d + b
    v[idx] = 1; return v

def ghz(n, d=2, sign=1):
    return torch.stack([ket([0] * n, d, n), ket([1] * n, d, n)], 1)

def ghzpm(n, d=2):
    a, b = ket([0] * n, d, n), ket([1] * n, d, n)
    return torch.stack([(a + b) / 2 ** .5, (a - b) / 2 ** .5], 1)

def wstate(n, d=2):
    v = torch.zeros(d ** n, dtype=CT)
    for j in range(n):
        bits = [0] * n; bits[j] = 1; v = v + ket(bits, d, n)
    return v / n ** .5

def dicke(n, k, d=2):
    v = torch.zeros(d ** n, dtype=CT)
    for S in itertools.combinations(range(n), k):
        bits = [1 if j in S else 0 for j in range(n)]; v = v + ket(bits, d, n)
    return v / v.norm()

def wcore(n, d=2):
    return torch.stack([ket([0] * n, d, n), wstate(n, d)], 1)

def kron(*vs):
    out = vs[0]
    for v in vs[1:]: out = torch.kron(out, v)
    return out

# ---------- the three laws of the reduction p = a^2 s + b^2 s' + 2ab q ----------
def cross_profile(x, y, n, d):
    """f[R] = <x y|F_R|x y> = Tr(rho^x_R rho^y_R)."""
    X0 = x.reshape((d,) * n); X1 = y.reshape((d,) * n); out = []
    for R in range(2 ** n):
        keep = [j for j in range(n) if R >> j & 1]; rest = [j for j in range(n) if not R >> j & 1]
        M0 = X0.permute(keep + rest).reshape(d ** len(keep), -1); M1 = X1.permute(keep + rest).reshape(d ** len(keep), -1)
        A = M0.conj().T @ M1          # (rest x rest):  Tr(M0 M0^+ M1 M1^+) = ||M0^+ M1||^2
        out.append((A.abs() ** 2).sum())
    return torch.stack(out)

def laws(U, n, d):
    """aggregated laws (length n+1) of X=|T| for s (u0u0), s' (u1u1), q (u0u1)."""
    u0, u1 = U[:, 0], U[:, 1]
    s = agg(walsh(cross_profile(u0, u0, n, d), n), n)
    s2 = agg(walsh(cross_profile(u1, u1, n, d), n), n)
    q = agg(walsh(cross_profile(u0, u1, n, d), n), n)
    return s, s2, q

def SSQ(U, n, d, cfun):
    s, s2, q = laws(U, n, d)
    c = torch.tensor([cfun(k) for k in range(n + 1)])
    return (c * s).sum(), (c * s2).sum(), (c * q).sum()
