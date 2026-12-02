"""agentMON library (numpy + torch).  C = V V^dag, V: (d^n, r).  Sites (C^d)^n.
f[R] = Tr (Tr_{R^c} C)^2 (bitmask R, bit j <-> site j);  p[T] = 2^-n sum_R (-1)^{|R&T|} f[R]."""
import itertools, math, numpy as np, torch
torch.set_default_dtype(torch.float64); torch.set_num_threads(4)
CT = torch.complex128
T_ = 2/3; LAM = 1 + 2*T_
def popc(x): return bin(x).count('1')
def c1(k, t=T_): return (-1)**k*((1+2*t)**k-1) + (2*t if k % 2 else 0)

def fprof(V, n, d, lib=torch):
    r = V.shape[1]; X = V.reshape((d,)*n + (r,)); out = []
    for R in range(2**n):
        keep = [j for j in range(n) if R >> j & 1]; rest = [j for j in range(n) if not R >> j & 1]
        M = X.permute(*(keep+rest+[n])).reshape(d**len(keep), -1) if lib is torch else np.transpose(X, keep+rest+[n]).reshape(d**len(keep), -1)
        if lib is torch:
            G = M @ M.conj().T if M.shape[0] <= M.shape[1] else M.conj().T @ M
            out.append((G.abs()**2).sum())
        else:
            G = M @ M.conj().T if M.shape[0] <= M.shape[1] else M.conj().T @ M
            out.append(np.sum(np.abs(G)**2))
    return torch.stack(out) if lib is torch else np.array(out)

def walsh(f, n):
    h = f.clone() if torch.is_tensor(f) else f.copy(); m = 1
    while m < 2**n:
        if torch.is_tensor(h):
            h = h.reshape(-1, 2, m); h = torch.stack([h[:, 0]+h[:, 1], h[:, 0]-h[:, 1]], 1).reshape(-1)
        else:
            h = h.reshape(-1, 2, m); h = np.stack([h[:, 0]+h[:, 1], h[:, 0]-h[:, 1]], 1).reshape(-1)
        m *= 2
    return h/2**n

def pat(V, n, d):
    lib = torch if torch.is_tensor(V) else np
    return walsh(fprof(V, n, d, lib), n)

SIZES = {}
def sizes(n):
    if n not in SIZES: SIZES[n] = np.array([popc(T) for T in range(2**n)])
    return SIZES[n]
def agg(p, n):
    s = sizes(n)
    if torch.is_tensor(p):
        return torch.stack([p[torch.tensor(s == k)].sum() for k in range(n+1)])
    return np.array([p[s == k].sum() for k in range(n+1)])

def Phi1(P, n, t=T_): return sum(c1(k, t)*P[k] for k in range(n+1))
def MON(P, n, d, t=T_): return sum(c1(k, t)*((d-1)*n+2*k)*P[k] for k in range(n+1))

def ket(bits, d):
    n = len(bits); v = np.zeros(d**n, complex); idx = 0
    for b in bits: idx = idx*d + b
    v[idx] = 1; return v
def kron(*vs):
    out = vs[0]
    for v in vs[1:]: out = np.kron(out, v)
    return out
def ghz(n, d=2): return np.stack([ket([0]*n, d), ket([1]*n, d)], 1)
def dicke(n, k, d=2):
    v = np.zeros(d**n, complex)
    for S in itertools.combinations(range(n), k): v += ket([1 if j in S else 0 for j in range(n)], d)
    return v/np.linalg.norm(v)
def orth(V):
    Q, _ = np.linalg.qr(V); return Q
def randframe(n, d, rng, r=2):
    return orth(rng.standard_normal((d**n, r)) + 1j*rng.standard_normal((d**n, r)))
def weighted(U, ws):
    return U*np.sqrt(np.array(ws))[None, :]
