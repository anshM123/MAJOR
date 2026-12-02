"""Torch version for adversarial searches (n=3, d=2)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from lib import LS, SUBS, NONEMPTY, Pi_pattern
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
CT = torch.complex128
LST = {S: torch.tensor(LS[S], dtype=CT) for S in SUBS}
Jt = torch.tensor(np.kron(np.array([[0, -1j], [1j, 0]]), np.array([[0, -1j], [1j, 0]])), dtype=CT)

def orth2(a, b):
    a = a / torch.linalg.norm(a); b = b - torch.vdot(a, b) * a
    return torch.stack([a, b / torch.linalg.norm(b)])

def frame_from(p):
    z = torch.complex(p[:32], p[32:64]).reshape(4, 8)
    return orth2(z[0], z[1]), orth2(z[2], z[3])

def AUV(U, V):
    return torch.stack([torch.kron(U[k], V[l]) for k in range(2) for l in range(2)]).T

def Pmats(U, V, ops=None):
    A = AUV(U, V); ops = ops or LST
    return {S: A.conj().T @ ops[S] @ A for S in ops}

def PT(P):
    return P.reshape(2, 2, 2, 2).permute(0, 3, 2, 1).reshape(4, 4)

def Mnorm(q):
    M = torch.complex(q[:4], q[4:8]).reshape(2, 2)
    return M / torch.sqrt(torch.abs(torch.linalg.det(M)) + 1e-300)

def ellM(P, M):
    v = M.reshape(-1)
    return torch.real(v.conj() @ PT(P) @ v)

def gtorch(P):
    P = (P + P.conj().T) / 2
    w, Q = torch.linalg.eigh(P)
    sq = Q @ torch.diag(torch.sqrt(torch.clamp(w, min=0)).to(CT)) @ Q.conj().T
    R = sq @ Jt @ P.conj() @ Jt @ sq
    ev = torch.linalg.eigvalsh((R + R.conj().T) / 2)
    r = torch.sqrt(torch.clamp(ev, min=1e-30)).flip(0)
    return r[1] + r[2] + r[3] - r[0]
