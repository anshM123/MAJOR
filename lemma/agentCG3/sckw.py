"""Strengthened CKW test (u=v CGSL form of FO#):  sum_j C(rho_jL)^2 + |<psi|sy^{x4}|psi*>|^2 <= 4 det rho_L, 4 qubits."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
sy = torch.tensor([[0, -1j], [1j, 0]]); Jt = torch.kron(sy, sy); Y4 = torch.kron(Jt, Jt)
def conc(r):
    r = (r + r.conj().T) / 2
    w, Q = torch.linalg.eigh(r); sq = Q @ torch.diag(torch.sqrt(torch.clamp(w, min=1e-18)).to(r.dtype)) @ Q.conj().T
    R = sq @ Jt @ r.conj() @ Jt @ sq
    l = torch.sqrt(torch.clamp(torch.linalg.eigvalsh((R + R.conj().T) / 2), min=1e-24)).flip(0)
    return torch.clamp(l[0] - l[1] - l[2] - l[3], min=0)
rng = np.random.default_rng(int(sys.argv[2])); n = 3
def obj(x):
    p = torch.tensor(x, requires_grad=True); psi = torch.complex(p[:16], p[16:]).reshape(2, 2, 2, 2)
    M = psi.reshape(-1, 2); det = 4 * torch.real(torch.linalg.det(M.T @ M.conj()))
    s = 0
    for j in range(n):
        A = torch.movedim(psi, (j, n), (0, 1)).reshape(4, -1); s = s + conc(A @ A.conj().T)**2
    v = psi.reshape(-1); s = s + torch.abs(v @ Y4 @ v)**2
    val = -s / (det + 1e-12); val.backward(); return val.item(), np.nan_to_num(p.grad.numpy().copy())
best = 0
for k in range(int(sys.argv[1])):
    r = minimize(obj, rng.standard_normal(32), jac=True, method='L-BFGS-B', options={'maxiter': 3000}); best = max(best, -r.fun)
print('max ratio', best)
