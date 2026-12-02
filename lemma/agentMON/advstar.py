"""Adversarial test of the 3-site star inequality P2 >= kappa P3 (kappa = 3) for rank-r PSD C on (C^d)^3.
usage: advstar.py d r nst seed  -> min of (P2 - 3 P3)/(Tr C)^2"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mlib import *
from scipy.optimize import minimize
d, r, nst, seed = map(int, sys.argv[1:5]); n = 3; D = d**n; rng = np.random.default_rng(seed)
sz = torch.tensor(sizes(n))
def val(x):
    V = torch.complex(x[:r*D], x[r*D:]).reshape(D, r)
    p = pat(V, n, d); P2 = p[sz == 2].sum(); P3 = p[sz == 3].sum()
    return (P2 - 3*P3)/(V.abs()**2).sum()**2
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = val(xt); v.backward(); return v.item(), xt.grad.numpy().copy()
best = 1e9
for k in range(nst):
    z = rng.standard_normal((D, r)) + 1j*rng.standard_normal((D, r))
    if k % 2: z = np.concatenate([ghz(3, d), np.zeros((D, r-2))], 1)[:, :r] + 0.2*z/np.sqrt(D) if r >= 2 else z
    x0 = np.concatenate([z.real.ravel(), z.imag.ravel()])
    res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 5000})
    best = min(best, res.fun)
print(f'star P2-3P3 d={d} rank={r}: adversarial min = {best:+.3e}')
