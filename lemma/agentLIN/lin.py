"""Lean numpy library for G_n-Lin (agentLIN). Conventions identical to agentG3Q/linlib.py.
Index of H_u (x) H_v: (hu, hv); hu = bits (site0 most significant).
Psi in V = Lambda^2 H (x) Lambda^2 H: Y[a,b,c,d] antisym in (a,b), (c,d); Psi = Y.transpose(0,2,1,3).reshape(D^2,D^2)."""
import itertools, numpy as np
s = np.array([0,1,-1,0])/np.sqrt(2); t1 = np.array([1,0,0,0.]); t2=np.array([0,0,0,1.]); t3=np.array([0,1,1,0])/np.sqrt(2)
SITE = [s, t1, t2, t3]
def subsets(n): return [S for r in range(n+1) for S in itertools.combinations(range(n), r)]
def kron(*a):
    out = np.array([1.0])
    for x in a: out = np.kron(out, x)
    return out
def site_to_uv(v, n):
    """vector indexed (u1 v1 u2 v2 ...) -> (u1..un v1..vn)"""
    perm = [2*j for j in range(n)] + [2*j+1 for j in range(n)]
    return v.reshape([2]*(2*n)).transpose(perm).reshape(-1)
def basis(n):
    out = {}
    for S in subsets(n):
        vecs = []
        for idx in itertools.product(range(4), repeat=n):
            if all(idx[j]==0 for j in S):
                vecs.append(site_to_uv(kron(*[SITE[i] for i in idx]), n))
        out[S] = np.array(vecs).T
    return out
def projV(Y):
    D = Y.shape[0]
    Y = Y - Y.transpose(1,0,2,3); Y = Y - Y.transpose(0,1,3,2)
    return Y.transpose(0,2,1,3).reshape(D*D, D*D)/4
def toY(Psi):
    D = int(round(np.sqrt(Psi.shape[0])))
    return Psi.reshape(D,D,D,D).transpose(0,2,1,3)
def rand_psi(n, rng):
    D = 2**n; Y = rng.standard_normal((D,)*4) + 1j*rng.standard_normal((D,)*4)
    P = projV(Y); return P/np.linalg.norm(P, 2)
def sectors(Psi, B, n):
    out = {}
    for S in subsets(n):
        sv = np.linalg.svd(B[S].T @ Psi @ B[S], compute_uv=False); out[S] = 2**len(S)*(sv.sum()-2*sv[0])
    return out
def F(Psi, B, n): return sum(sectors(Psi, B, n).values())
def sitewise_swap(Y, j, n, leg):
    """swap the bit of site j between the two u-copies (leg='u': axes 0,1) or v-copies (axes 2,3)."""
    D = 2**n; sh = [2]*n
    T = Y.reshape(sh*4)
    a0, a1 = (0, 1) if leg=='u' else (2, 3)
    perm = list(range(4*n)); perm[a0*n+j], perm[a1*n+j] = a1*n+j, a0*n+j
    return T.transpose(perm).reshape(D,D,D,D)
def parity_component(Psi, Ku, Kv, n):
    Y = toY(Psi)
    for j in range(n):
        for leg, K in (('u',Ku),('v',Kv)):
            sg = -1 if j in K else 1
            Y = (Y + sg*sitewise_swap(Y, j, n, leg))/2
    D = 2**n
    return Y.transpose(0,2,1,3).reshape(D*D, D*D)
def odd_subsets(n): return [K for K in subsets(n) if len(K)%2==1]
# ---------- magic basis ----------
_tI = np.array([1,0,0,1])/np.sqrt(2); _tZ = np.array([1,0,0,-1])/np.sqrt(2); _tX = np.array([0,1,1,0])/np.sqrt(2)
MAG = [s.astype(complex), _tI.astype(complex), 1j*_tZ, 1j*_tX]
def magic(n):
    cols = [site_to_uv(kron(*[MAG[i] for i in idx]), n) for idx in itertools.product(range(4), repeat=n)]
    return np.array(cols).T          # D^2 x 4^n unitary
def to_magic(Psi, n):
    Mg = magic(n); return Mg.T @ Psi @ Mg
def from_magic(T, n):
    Mg = magic(n); return Mg.conj() @ T @ Mg.conj().T
def sector_idx(S, n):
    return [k for k, idx in enumerate(itertools.product(range(4), repeat=n)) if all(idx[j]==0 for j in S)]
def Fm(T, n, detail=False):
    tot = 0; out = {}
    for S in subsets(n):
        I = sector_idx(S, n); sv = np.linalg.svd(T[np.ix_(I,I)], compute_uv=False)
        out[S] = 2**len(S)*(sv.sum()-2*sv[0]); tot += out[S]
    return (tot, out) if detail else tot
