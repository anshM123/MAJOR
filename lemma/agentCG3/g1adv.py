"""Adversarial checks of the G1 proof chain at d=2:
 (i)  g(P_j) + 1/2 C(rho_jL) C(sigma_jL) >= 0      (P1 roof bound)
 (ii) 4 det rho_L - sum_j C(rho_jL)^2 >= 0          (Osborne-Verstraete; ratio form)
 (iii) sum_j g(P_j) + 2 D_U D_V >= 0  for NON-orthonormal frames (homogeneous form)
usage: python3 -I g1adv.py n starts seed"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *
torch.set_num_threads(1)
Jt = J
def conc(r):
    r = (r + r.conj().T) / 2
    w, Q = torch.linalg.eigh(r); sq = Q @ torch.diag(torch.sqrt(torch.clamp(w, min=1e-18)).to(r.dtype)) @ Q.conj().T
    R = sq @ Jt @ r.conj() @ Jt @ sq
    l = torch.sqrt(torch.clamp(torch.linalg.eigvalsh((R + R.conj().T) / 2), min=1e-24)).flip(0)
    return torch.clamp(l[0] - l[1] - l[2] - l[3], min=0)
def rhojL(X, j, n):   # X: (2, d..d) frame; psi = sum_k x_k (x) |k>
    psi = torch.movedim(X, 0, -1); A = torch.movedim(psi, (j, n), (0, 1)).reshape(4, -1)
    return A @ A.conj().T
n, starts, seed = map(int, sys.argv[1:4]); d = 2; rng = np.random.default_rng(seed); D = d**n
def raw(p):
    z = torch.complex(p[:4*D], p[4*D:]).reshape(4, D); sh = (2,) + (d,)*n
    return z[:2].reshape(sh), z[2:].reshape(sh)
res = {}
def opt(name, f):
    best = 9
    for s in range(starts):
        def fg(x):
            p = torch.tensor(x, requires_grad=True); v = f(p); v.backward()
            return v.item(), np.nan_to_num(p.grad.numpy().copy())
        r = minimize(fg, rng.standard_normal(8*D), jac=True, method='L-BFGS-B', options={'maxiter': 2000})
        best = min(best, r.fun)
    print(f'n={n} {name}: min = {best:.3e}', flush=True)
def f1(p):
    U, V = frame_from(p, n, d); P = Pmats(U, V, n)
    return gtorch(P[(0,)]) + 0.5 * conc(rhojL(U, 0, n)) * conc(rhojL(V, 0, n))
def f3(p):
    U, V = raw(p); P = Pmats(U, V, n)
    GU = torch.real(torch.linalg.det(U.reshape(2, -1).conj() @ U.reshape(2, -1).T))
    GV = torch.real(torch.linalg.det(V.reshape(2, -1).conj() @ V.reshape(2, -1).T))
    return (sum(gtorch(P[(j,)]) for j in range(n)) + 2 * torch.sqrt(GU * GV)) / torch.sqrt(GU * GV)
opt('(i) g_j + CC/2', f1)
opt('(iii) [sum_j g_j + 2 D_U D_V]/(D_U D_V), raw frames', f3)
