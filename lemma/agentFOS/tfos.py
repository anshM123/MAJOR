"""torch versions: frames -> Bloch data, exact g_j, components, FO# excess and lower-bound variants."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
CT = torch.complex128
from fos import PA, PAULI2
PT = torch.tensor(np.stack([np.stack([np.stack([PAULI2[(j, m, n)] for n in range(4)]) for m in range(4)]) for j in range(3)]), dtype=CT)  # 3x4x4x16x16
Jt = torch.tensor(np.kron(PA[2], PA[2]), dtype=CT)

def orth2(a, b):
    a = a / torch.linalg.norm(a); b = b - torch.vdot(a, b) * a
    return a, b / torch.linalg.norm(b)

def frames(p):
    z = torch.complex(p[:32], p[32:64]).reshape(4, 8)
    u0, u1 = orth2(z[0], z[1]); v0, v1 = orth2(z[2], z[3])
    return (u0, u1), (v0, v1)

def psi_of(U):
    e0 = torch.tensor([1, 0], dtype=CT); e1 = torch.tensor([0, 1], dtype=CT)
    return (torch.kron(U[0], e0) + torch.kron(U[1], e1)) / np.sqrt(2)

def Rall(psi):
    # 3x4x4 real
    return torch.real(torch.einsum('a,jmnab,b->jmn', psi.conj(), PT, psi))

def comps(R):
    a = (R[:, 1:, 0] ** 2).sum(1); tau = (R[:, 1:, 1:] ** 2).sum((1, 2)); m = tau - a
    Ms = m.sum()
    D2 = (3 + 2 * m - Ms) / 8; X2 = (Ms - 1) / 8
    return D2, X2

def sq(x): return torch.sqrt(torch.clamp(x, min=1e-300))

def gtorch_from_R(R, S):
    """exact g via 4x4 P built from Pauli data: P^Gamma-free route: use Lorentz-form W and the r-formula on P.
    Simpler: build two-qubit rho, sigma from R,S and the P matrix by the CG3 identity is messy; instead use g = min over
    Lorentz is not differentiable -> we build P directly from frames elsewhere."""
    raise NotImplementedError

def red(x, y, j):
    X = torch.movedim(x.reshape(2, 2, 2), j, 0).reshape(2, 4); Y = torch.movedim(y.reshape(2, 2, 2), j, 0).reshape(2, 4)
    return X @ Y.conj().T

def Pj(U, V, j):
    rows = []
    for k in range(2):
        for l in range(2):
            row = []
            for k2 in range(2):
                for l2 in range(2):
                    a = torch.vdot(U[k], U[k2]) * torch.vdot(V[l], V[l2])
                    b = torch.trace(red(U[k2], U[k], j) @ red(V[l2], V[l], j))
                    row.append(a - b)
            rows.append(torch.stack(row))
    return torch.stack(rows)

def gval(P):
    P = (P + P.conj().T) / 2
    w, Q = torch.linalg.eigh(P)
    s = Q @ torch.diag(torch.sqrt(torch.clamp(w, min=0)).to(CT)) @ Q.conj().T
    M = s @ Jt @ P.conj() @ Jt @ s
    ev = torch.linalg.eigvalsh((M + M.conj().T) / 2)
    r = torch.sqrt(torch.clamp(ev, min=1e-30)).flip(0)
    return r[1] + r[2] + r[3] - r[0]

def data(p):
    U, V = frames(p); R = Rall(psi_of(U)); S = Rall(psi_of(V))
    return U, V, R, S

def budget(R, S, c=-3.0):
    D2U, X2U = comps(R); D2V, X2V = comps(S)
    return (sq(D2U) * sq(D2V)).sum() + c * sq(X2U) * sq(X2V)

def exc_exact(p, c=-3.0):
    U, V, R, S = data(p)
    return sum(gval(Pj(U, V, j)) for j in range(3)) + 2 * budget(R, S, c)

def lb2(R, S):
    """g >= 1 - a.a' - ||T'^T T||_* - |T^T a'| - |T'^T a|"""
    out = []
    for j in range(3):
        a = R[j, 1:, 0]; T = R[j, 1:, 1:]; ap = S[j, 1:, 0]; Tp = S[j, 1:, 1:]
        nuc = torch.linalg.svdvals(Tp.T @ T).sum()
        out.append(1 - a @ ap - nuc - torch.linalg.norm(T.T @ ap) - torch.linalg.norm(Tp.T @ a))
    return torch.stack(out)

def exc_lb2(p, c=-3.0):
    U, V, R, S = data(p)
    return lb2(R, S).sum() + 2 * budget(R, S, c)

def exc_uv(p, c=-3.0):
    U, V = frames(p); R = Rall(psi_of(U))
    return sum(gval(Pj(U, U, j)) for j in range(3)) + 2 * budget(R, R, c)

def kappa_stats(p):
    U, V = frames(p); R = Rall(psi_of(U))
    out = []
    for j in range(3):
        a = R[j, 1:, 0]; T = R[j, 1:, 1:]
        g = gval(Pj(U, U, j)).item()
        out.append((g, 1 - (T**2).sum().item() - (a**2).sum().item(), (T**2).sum().item(), (a**2).sum().item()))
    return out

def asum(p):
    U, V, R, S = data(p)
    return (R[:, 1:, 0] ** 2).sum() + (S[:, 1:, 0] ** 2).sum()

def make_pen(lam):
    return lambda p: exc_exact(p) - lam * asum(p)

def split_obj(p, j=0):
    """Delta_j + S0/3 where Delta_j = g_j - 1 + 4 D_j D'_j - c c',  S0 = 3cc' + (c^2+c'^2)/2"""
    U, V, R, S = data(p)
    D2U, X2U = comps(R); D2V, X2V = comps(S)
    c = sq(1 - 4 * X2U); cp = sq(1 - 4 * X2V)
    g = gval(Pj(U, V, j))
    Dl = g - 1 + 4 * sq(D2U[j]) * sq(D2V[j]) - c * cp
    S0 = 3 * c * cp + (c ** 2 + cp ** 2) / 2
    return Dl + S0 / 3
