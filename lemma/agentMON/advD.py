"""Star in purified form: sum_k D_k <= 0, D_k = 2 Tr rho_{kL}^2 - Tr rho_k^2 - Tr rho_L^2, for a state on sites 1,2,3 (dim d)
and a qubit L.  For PURE global states this is P2 >= 3 P3 for the rank-2 C = Tr_L.  Here also test MIXED global states
(rank r) and a qutrit L (dL).  usage: advD.py d dL r nst seed -> max of sum_k D_k"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64)
d, dL, r, nst, seed = map(int, sys.argv[1:6]); D = d**3*dL; rng = np.random.default_rng(seed)
def red(rho, keep):   # rho on (d,d,d,dL); keep list of axes
    dims = [d, d, d, dL]; X = rho.reshape(dims+dims); n = 4
    letters = 'abcdefgh'; up = list(letters[:4]); lo = list(letters[4:8])
    for j in range(4):
        if j not in keep: lo[j] = up[j]
    out = ''.join(up[j] for j in keep) + ''.join(lo[j] for j in keep)
    Y = torch.einsum(''.join(up)+''.join(lo)+'->'+out, X)
    m = int(np.prod([dims[j] for j in keep])); return Y.reshape(m, m)
def pur(M): return (M.abs()**2).sum().real
def val(x):
    V = torch.complex(x[:D*r], x[D*r:]).reshape(D, r); rho = V@V.conj().T; rho = rho/torch.trace(rho).real
    s = 0
    for k in range(3): s = s + 2*pur(red(rho, [k, 3])) - pur(red(rho, [k])) - pur(red(rho, [3]))
    return -s
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = val(xt); v.backward(); return v.item(), xt.grad.numpy().copy()
best = -1e9
for k in range(nst):
    x0 = rng.standard_normal(2*D*r)
    res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 5000})
    best = max(best, -res.fun)
print(f'sum_k D_k: d={d} dL={dL} global rank {r}: adversarial max = {best:+.4e}')
