"""adversarial: minimise (max_e V2 - sumC2)/eps at sigma = (1-eps) psi psi^+ + eps D D^+.  usage: eps r starts seed"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from tl import *
eps = float(sys.argv[1]); r = int(sys.argv[2]); starts = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4]))
n = 2*3*r*2
def P_of(x):
    Z = torch.complex(x[:n//2], x[n//2:]).reshape(2, 3, r)
    a = Z[:, :, :1]/torch.linalg.norm(Z[:, :, :1]); b = Z[:, :, 1:]/torch.linalg.norm(Z[:, :, 1:])
    return torch.cat([np.sqrt(1-eps)*a, np.sqrt(eps)*b], 2)
def inner(P, e0):
    def f(y):
        q = torch.tensor(y, requires_grad=True); v = -V2T(P, torch.complex(q[:3], q[3:])); v.backward(); return v.item(), q.grad.numpy().copy()
    best = None
    for y0 in [e0] + [rng.standard_normal(6) for _ in range(3)]:
        o = minimize(f, y0, jac=True, method='L-BFGS-B', options={'gtol': 1e-12})
        if best is None or o.fun < best.fun: best = o
    return best
st = {'e': rng.standard_normal(6)}
def outer(x):
    xt = torch.tensor(x, requires_grad=True); P = P_of(xt)
    o = inner(P.detach(), st['e']); st['e'] = o.x
    q = torch.tensor(o.x); g = (V2T(P, torch.complex(q[:3], q[3:])) - lhsT(P))/eps
    g.backward(); return g.item(), np.nan_to_num(xt.grad.numpy().copy())
best = 1e9
for s in range(starts):
    o = minimize(outer, rng.standard_normal(n), jac=True, method='L-BFGS-B', options={'maxiter': 300})
    x = torch.tensor(o.x); P = P_of(x); oi = inner(P, st['e']); g = (-oi.fun - lhsT(P).item())/eps
    print(f' start {s}: gap/eps = {g:.5f}  sumC2 {lhsT(P).item():.4f} T {TT(P).item():.4f}', flush=True)
    if g < best: best = g; np.save(f'np_{r}_{sys.argv[1]}.npy', P.numpy())
print('min gap/eps', best)
