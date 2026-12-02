"""Test: N(T) >= 2||T|| + 2(3^n-1)|T_{0^n}|  (sector-empty top vector free, all others at s^n)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from tlin import Mag
from scipy.optimize import minimize
n = int(sys.argv[1]); M = Mag(n); D = 2**n; m = D**4; rng = np.random.default_rng(0)
def G(T):
    N = 0
    for S, I in M.idx.items(): N = N + 2**len(S)*torch.linalg.svdvals(T[I][:, I]).sum()
    return N - 2*torch.linalg.matrix_norm(T, ord=2) - 2*(3**n-1)*torch.abs(T[0,0])
def fg(x):
    p = torch.tensor(x, requires_grad=True); T = M.T_from_p(p); v = G(T)/torch.linalg.matrix_norm(T, ord=2); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
best = 9
for st in range(3):
    x = rng.standard_normal(2*m)
    for k in range(5): r = minimize(fg, x, jac=True, method='L-BFGS-B', options={'maxiter':2000}); x = r.x
    best = min(best, r.fun)
print(f'n={n}: min [N - 2||T|| - 2(3^n-1)|T_0|]/||T|| = {best:.4e}')
