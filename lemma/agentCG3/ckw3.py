"""Adversarial test of plane-compressed CKW for qutrit sites + logical qubit L:
   sum_j sum_{planes pi of fixed ONB at site j} C(rho^pi_{jL})^2 <= 4 det rho_L   (pure psi on (C^d)^n (x) C^2).
usage: python3 -I ckw3.py n d starts seed"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
sy = torch.tensor([[0, -1j], [1j, 0]]); Jt = torch.kron(sy, sy)
def conc(r):
    r = (r + r.conj().T) / 2
    w, Q = torch.linalg.eigh(r); sq = Q @ torch.diag(torch.sqrt(torch.clamp(w, min=1e-18)).to(r.dtype)) @ Q.conj().T
    R = sq @ Jt @ r.conj() @ Jt @ sq
    l = torch.sqrt(torch.clamp(torch.linalg.eigvalsh((R + R.conj().T) / 2), min=1e-24)).flip(0)
    return torch.clamp(l[0] - l[1] - l[2] - l[3], min=0)
n, d, starts, seed = map(int, sys.argv[1:5]); rng = np.random.default_rng(seed)
D = d**n; planes = [(a, b) for a in range(d) for b in range(a + 1, d)]
def obj(x):
    p = torch.tensor(x, requires_grad=True)
    psi = torch.complex(p[:2*D], p[2*D:]).reshape((d,)*n + (2,))
    M = psi.reshape(-1, 2); rL = M.T @ M.conj(); nrm = torch.real(torch.trace(rL))
    val = 4 * torch.real(torch.linalg.det(rL))
    for j in range(n):
        A = torch.movedim(psi, (j, n), (0, 1)).reshape(d, 2, -1)
        for (a, b) in planes:
            B = A[[a, b]].reshape(4, -1); r = B @ B.conj().T
            val = val - conc(r)**2
    val = -(4 * torch.real(torch.linalg.det(rL)) - val) / (4 * torch.real(torch.linalg.det(rL)) + 1e-12)  # = -ratio
    val.backward(); return val.item(), np.nan_to_num(p.grad.numpy().copy())
best = 9
for s in range(starts):
    r = minimize(obj, rng.standard_normal(4*D), jac=True, method='L-BFGS-B', options={'maxiter': 3000})
    best = min(best, r.fun); print(f' start {s}: {r.fun:.3e}', flush=True)
print(f'n={n} d={d}: max sum C^2 / (4 det rhoL) = {-best:.10f}')
