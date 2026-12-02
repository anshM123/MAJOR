"""Common helpers (numpy + torch). Conventions: rho on C^2_L (x) C^d_B, index order (L,B) -> 2*d."""
import numpy as np, torch
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
sy = np.array([[0, -1j], [1j, 0]]); J = np.kron(sy, sy)
PAULI = [np.array([[0,1],[1,0]],complex), sy, np.array([[1,0],[0,-1]],complex)]
def conc(r):
    """Wootters concurrence of an (unnormalised) 4x4 PSD matrix, homogeneous degree 1."""
    r = (r + r.conj().T)/2
    w, Q = np.linalg.eigh(r); sq = Q @ np.diag(np.sqrt(np.clip(w, 0, None))) @ Q.conj().T
    R = sq @ J @ r.conj() @ J @ sq
    l = np.sqrt(np.clip(np.linalg.eigvalsh((R+R.conj().T)/2), 0, None))[::-1]
    return max(0.0, l[0]-l[1]-l[2]-l[3])
def compress(rho, d, plane):
    """rho on L(2) x B(d); return 4x4 compression to plane (a,b) of B, order (L, B')."""
    idx = [2*0+0]  # placeholder
    idx = [l*d + a for l in range(2) for a in plane]
    return rho[np.ix_(idx, idx)]
def planes(d): return [(a, b) for a in range(d) for b in range(a+1, d)]
def lhs(rho, d): return sum(conc(compress(rho, d, p))**2 for p in planes(d))
def rhoL(rho, d): return np.trace(rho.reshape(2, d, 2, d), axis1=1, axis2=3)
def T(rho, d): return 4*np.real(np.linalg.det(rhoL(rho, d)))
