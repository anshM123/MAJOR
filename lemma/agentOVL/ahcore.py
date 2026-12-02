"""Core evaluator for AH / H quantities (agentLIFT).
Vectors are numpy arrays of length d**n (site 0 most significant).
f(K) = <u0 v1|F_K|u1 v0> = Tr[Tr_{K^c}(u1 u0^*) Tr_{K^c}(v0 v1^*)].
"""
import numpy as np, itertools
t = 2/3

def subsets(n):
    return [K for K in itertools.product([0, 1], repeat=n)]

def mat(u, K, d, n):
    """reshape vector into matrix rows = sites in K, cols = sites not in K"""
    T = u.reshape([d]*n)
    ks = [j for j in range(n) if K[j]]
    ns = [j for j in range(n) if not K[j]]
    return T.transpose(ks + ns).reshape(d**len(ks), d**len(ns))

def fK(a, b, c, e, K, d, n):
    """<a b|F_K|c e> = Tr[ (C A^*) (E B^*) ]"""
    A = mat(a, K, d, n); B = mat(b, K, d, n); C = mat(c, K, d, n); E = mat(e, K, d, n)
    X = C @ A.conj().T
    Y = E @ B.conj().T
    return np.sum(X * Y.T)

def mobius(F, n, tt=t):
    """sector values s_S = tt^|S| sum_{K subset S} (-1)^|K| F[K]"""
    out = {}
    for S in subsets(n):
        val = 0
        for K in subsets(n):
            if all(K[j] <= S[j] for j in range(n)):
                val += (-1)**sum(K) * F[K]
        out[S] = tt**sum(S) * val
    return out

def quantities(u0, u1, v0, v1, d=3, n=None, tt=t):
    if n is None:
        n = int(round(np.log(len(u0))/np.log(d)))
    Ks = subsets(n)
    Fc = {K: fK(u0, v1, u1, v0, K, d, n) for K in Ks}
    F0 = {K: fK(u0, v0, u0, v0, K, d, n) for K in Ks}
    F1 = {K: fK(u1, v1, u1, v1, K, d, n) for K in Ks}
    zs = mobius(Fc, n, tt)
    s0 = mobius(F0, n, tt); s1 = mobius(F1, n, tt)
    e0 = sum(s0[S] for S in Ks if sum(S) > 0).real
    e1 = sum(s1[S] for S in Ks if sum(S) > 0).real
    def wedge(a, b):
        return np.sqrt(max(np.vdot(a, a).real*np.vdot(b, b).real - abs(np.vdot(a, b))**2, 0))
    DU = wedge(u0, u1); DV = wedge(v0, v1)
    zd = {S: zs[S] for S in Ks if sum(S) > 0}
    return zd, e0, e1, DU, DV

def ah_slack(u0, u1, v0, v1, d=3, tt=t):
    zd, e0, e1, DU, DV = quantities(u0, u1, v0, v1, d, tt=tt)
    rhs = tt*DU*DV + np.sqrt(max(e0, 0)*max(e1, 0))
    return rhs - sum(abs(z) for z in zd.values()), rhs - abs(sum(zd.values()))

def ket(word, d=3):
    v = np.zeros(d**len(word), dtype=complex)
    idx = 0
    for w in word:
        idx = idx*d + w
    v[idx] = 1
    return v

def prod(*vs):
    out = np.array([1.0+0j])
    for v in vs:
        out = np.kron(out, v)
    return out

def rand(D, rng):
    x = rng.standard_normal(D) + 1j*rng.standard_normal(D)
    return x/np.linalg.norm(x)
