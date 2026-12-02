"""torch helpers: concurrence, plane compressions, T, R(rho,Q) for rho on L(2) x B(d)."""
import torch
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
sy = torch.tensor([[0, -1j], [1j, 0]]); Jt = torch.kron(sy, sy)
def lam(r):
    r = (r + r.conj().T)/2
    w, Q = torch.linalg.eigh(r); sq = Q @ torch.diag(torch.sqrt(torch.clamp(w, min=1e-18)).to(r.dtype)) @ Q.conj().T
    R = sq @ Jt @ r.conj() @ Jt @ sq
    return torch.sqrt(torch.clamp(torch.linalg.eigvalsh((R + R.conj().T)/2), min=1e-24)).flip(0)
def conc(r):
    l = lam(r); return torch.clamp(l[0]-l[1]-l[2]-l[3], min=0)
def planes(d): return [(a, b) for a in range(d) for b in range(a+1, d)]
def comp(rho, d, p):
    idx = [l*d + a for l in range(2) for a in p]; return rho[idx][:, idx]
def Tval(rho, d):
    R4 = rho.reshape(2, d, 2, d); rL = torch.einsum('lama->lm', R4)
    return 4*torch.real(rL[0, 0]*rL[1, 1] - rL[0, 1]*rL[1, 0])
def orth(W):
    G = W.conj().T @ W; w, U = torch.linalg.eigh(G)
    return W @ (U @ torch.diag((w.clamp(min=1e-14))**-0.5).to(W.dtype) @ U.conj().T)
def Rval(rho, d, Q):
    R4 = rho.reshape(2, d, 2, d)
    M = torch.einsum('ka,lamb,kb->klm', Q, R4, Q.conj())
    tr = torch.real(M[:, 0, 0] + M[:, 1, 1]); det = torch.real(M[:, 0, 0]*M[:, 1, 1] - M[:, 0, 1]*M[:, 1, 0])
    return torch.sum(4*det/(tr + 1e-15)) * torch.real(torch.trace(rho))
