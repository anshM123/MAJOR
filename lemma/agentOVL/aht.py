"""Torch evaluator for AH quantities with autograd (agentLIFT)."""
import torch, itertools, numpy as np
torch.set_default_dtype(torch.float64)
CD = torch.complex128
t = 2/3

_cache = {}
def setup(n, d=3):
    key = (n, d)
    if key in _cache:
        return _cache[key]
    Ks = list(itertools.product([0, 1], repeat=n))
    perms = []
    for K in Ks:
        ks = [j for j in range(n) if K[j]]; ns = [j for j in range(n) if not K[j]]
        perms.append((ks + ns, d**len(ks), d**len(ns)))
    # Mobius matrix: s_S = t^|S| sum_{K<=S} (-1)^|K| F_K
    Mb = np.zeros((len(Ks), len(Ks)))
    for a, S in enumerate(Ks):
        for b, K in enumerate(Ks):
            if all(K[j] <= S[j] for j in range(n)):
                Mb[a, b] = (-1)**sum(K)
    sizes = np.array([sum(S) for S in Ks])
    _cache[key] = (Ks, perms, torch.tensor(Mb, dtype=CD), torch.tensor(sizes))
    return _cache[key]

def mat(u, perm, n, d):
    p, r, c = perm
    return u.reshape([d]*n).permute(p).reshape(r, c)

def Fvals(a, b, c, e, n, d=3):
    """vector of <a b|F_K|c e> over K"""
    Ks, perms, Mb, sizes = setup(n, d)
    out = []
    for perm in perms:
        A = mat(a, perm, n, d); B = mat(b, perm, n, d); C = mat(c, perm, n, d); E = mat(e, perm, n, d)
        X = C @ A.conj().T
        Y = E @ B.conj().T
        out.append((X * Y.T).sum())
    return torch.stack(out)

def sectors(F, n, d=3, tt=t):
    Ks, perms, Mb, sizes = setup(n, d)
    w = torch.tensor([tt**s for s in sizes.tolist()], dtype=CD)
    return w * (Mb @ F)

def quantities(u0, u1, v0, v1, n, d=3, tt=t):
    zs = sectors(Fvals(u0, v1, u1, v0, n, d), n, d, tt)
    s0 = sectors(Fvals(u0, v0, u0, v0, n, d), n, d, tt)
    s1 = sectors(Fvals(u1, v1, u1, v1, n, d), n, d, tt)
    e0 = s0[1:].sum().real; e1 = s1[1:].sum().real
    def wedge2(a, b):
        return (torch.vdot(a, a).real*torch.vdot(b, b).real - torch.vdot(a, b).abs()**2)
    return zs[1:], e0, e1, wedge2(u0, u1), wedge2(v0, v1)

def sabs(z, eps=1e-18):
    return torch.sqrt(z.real**2 + z.imag**2 + eps)

def ah_slack(u0, u1, v0, v1, n, d=3, tt=t, homog=False):
    zs, e0, e1, DU2, DV2 = quantities(u0, u1, v0, v1, n, d, tt)
    rhs = tt*torch.sqrt(torch.clamp(DU2*DV2, min=0) + 1e-30) + torch.sqrt(torch.clamp(e0*e1, min=0) + 1e-30)
    lhs = sabs(zs.sum()) if homog else sabs(zs).sum()
    return rhs - lhs

def cvec(p):
    D = p.shape[0]//2
    x = torch.complex(p[:D], p[D:])
    return x/torch.linalg.vector_norm(x)

def minimize(fun, x0, iters=300):
    x = torch.tensor(x0, requires_grad=True)
    opt = torch.optim.LBFGS([x], lr=1, max_iter=iters, tolerance_grad=1e-12, tolerance_change=1e-15,
                            history_size=50, line_search_fn='strong_wolfe')
    def closure():
        opt.zero_grad()
        v = fun(x)
        v.backward()
        return v
    try:
        opt.step(closure)
    except Exception as ex:
        pass
    with torch.no_grad():
        return fun(x).item(), x.detach().clone()

def ket(word, d=3):
    v = torch.zeros(d**len(word), dtype=CD)
    idx = 0
    for w in word:
        idx = idx*d + w
    v[idx] = 1
    return v

def kron(*vs):
    out = torch.ones(1, dtype=CD)
    for v in vs:
        out = torch.kron(out, v)
    return out
