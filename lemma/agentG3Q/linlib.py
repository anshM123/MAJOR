"""Lin version: F_n(Psi) = sum_S 2^{|S|}(||Psi|W_S||_1 - 2||Psi|W_S||), Psi in Lambda^2 H_u (x) Lambda^2 H_v,
viewed as symmetric bilinear form on H_u (x) H_v. Index of H_u(x)H_v: (hu, hv)."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
CT = torch.complex128
s = np.array([0,1,-1,0])/np.sqrt(2); t1 = np.array([1,0,0,0.]); t2=np.array([0,0,0,1.]); t3=np.array([0,1,1,0])/np.sqrt(2)
SITE = [s, t1, t2, t3]
def subsets(n): return [S for r in range(n+1) for S in itertools.combinations(range(n), r)]
def kron(*a):
    out = np.array([1.0])
    for x in a: out = np.kron(out, x)
    return out
def basis(n):
    D = 2**n; out = {}
    for S in subsets(n):
        vecs = []
        for idx in itertools.product(range(4), repeat=n):
            if all(idx[j]==0 for j in S):
                v = kron(*[SITE[i] for i in idx]).reshape([2]*(2*n))   # (u1 v1 u2 v2 ...) per site
                perm = [2*j for j in range(n)] + [2*j+1 for j in range(n)]
                vecs.append(v.transpose(perm).reshape(D*D))
        out[S] = torch.tensor(np.array(vecs).T, dtype=CT)
    return out
def psi_from(p, n):
    D = 2**n; m = D**4
    Y = torch.complex(p[:m], p[m:2*m]).reshape(D,D,D,D)
    Y = Y - Y.permute(1,0,2,3); Y = Y - Y.permute(0,1,3,2)
    Psi = Y.permute(0,2,1,3).reshape(D*D, D*D)
    return Psi / torch.linalg.matrix_norm(Psi, ord=2)
def F(Psi, B, n, weights=None):
    tot = 0
    for S in subsets(n):
        w = 1.0 if weights is None else weights[S]
        sv = torch.linalg.svdvals(B[S].T @ Psi @ B[S]); tot = tot + w*2**len(S)*(sv.sum() - 2*sv[0])
    return tot
def product_psi(U, V):
    wU = np.outer(U[0],U[1])-np.outer(U[1],U[0]); wV = np.outer(V[0],V[1])-np.outer(V[1],V[0])
    return torch.tensor(np.kron(wU, wV), dtype=CT)
