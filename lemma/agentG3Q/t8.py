import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from tlib import *
from scipy.optimize import minimize
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'t2.py')).read().split('# check against physical')[0])
BSt = {S: torch.tensor(BS[S], dtype=CT) for S in SUBS}
def F_of(wU, wV):
    Psi = torch.kron(wU, wV)
    tot = 0
    for S in SUBS:
        tau = BSt[S].T @ Psi @ BSt[S]; s = torch.linalg.svdvals(tau)
        tot = tot + 2**len(S)*(s.sum() - 2*s[0])
    return tot
def antisym(p):
    A = torch.complex(p[:64], p[64:]).reshape(8,8); A = A - A.T
    return A / torch.linalg.norm(A)   # normalise Frobenius
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = F_of(antisym(p[:128]), antisym(p[128:])); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
rng = np.random.default_rng(0)
for s in range(6):
    r = minimize(fg, rng.standard_normal(256), jac=True, method='L-BFGS-B', options={'maxiter':3000})
    p = torch.tensor(r.x); wU = antisym(p[:128]); 
    print(f'start {s}: min F = {r.fun:.4e}; sv(wU) = {np.round(torch.linalg.svdvals(wU).numpy(),3)}', flush=True)
