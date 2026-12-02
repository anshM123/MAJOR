"""torch versions. Psi as tensor (2,3,r) complex."""
import numpy as np, torch
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
sy = torch.tensor([[0, -1j], [1j, 0]]); Jt = torch.kron(sy, sy)
PL = [(0, 1), (0, 2), (1, 2)]
def tauT(P, pl):
    W = P[:, list(pl), :].reshape(4, -1); return W.T @ Jt @ W
def concT(P, pl):
    s = torch.linalg.svdvals(tauT(P, pl))
    if s.shape[0] < 4: s = torch.cat([s, torch.zeros(4 - s.shape[0])])
    return torch.clamp(s[0]-s[1]-s[2]-s[3], min=0)
def lhsT(P): return sum(concT(P, p)**2 for p in PL)
def blT(M): return torch.real(M[0, 0]+M[1, 1]), torch.stack([2*torch.real(M[0, 1]), -2*torch.imag(M[0, 1]), torch.real(M[0, 0]-M[1, 1])])
def V2T(P, e):
    e = e/torch.sqrt(torch.sum(torch.abs(e)**2))
    X = torch.einsum('a,lac->lc', e.conj(), P); M1 = X @ X.conj().T
    M = torch.einsum('lac,mac->lm', P, P.conj()); M2 = M - M1
    (p1, s1), (p2, s2) = blT(M1), blT(M2)
    return torch.sum((p2*s1 - p1*s2)**2)/(p1*p2*(p1+p2))
def TT(P):
    M = torch.einsum('lac,mac->lm', P, P.conj()); return 4*torch.real(M[0, 0]*M[1, 1]-M[0, 1]*M[1, 0])
def orthT(W):
    G = W.conj().T @ W; w, U = torch.linalg.eigh(G)
    return W @ (U @ torch.diag((w.clamp(min=1e-14))**-0.5).to(W.dtype) @ U.conj().T)
def VKT(P, Q):
    """variance for rank-1 POVM with rows of Q (K x 3, Q^dag Q = I): sum_k |s_k - p_k s|^2/p_k (Tr sigma = 1 assumed via normalisation)"""
    X = torch.einsum('ka,lac->klc', Q.conj(), P); M = X @ X.conj().transpose(1, 2)
    p = torch.real(M[:, 0, 0]+M[:, 1, 1])
    s = torch.stack([2*torch.real(M[:, 0, 1]), -2*torch.imag(M[:, 0, 1]), torch.real(M[:, 0, 0]-M[:, 1, 1])], 1)
    tot = p.sum(); a = s.sum(0)
    return tot*torch.sum(torch.sum(s**2, 1)/p) - torch.sum(a**2)
