"""adversarial: minimise (V_K - sumC2)/eps near pure, V_K = max over rank-1 POVMs with K outcomes (K=3: bases).  usage: eps r K starts seed"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from tl import *
eps = float(sys.argv[1]); r = int(sys.argv[2]); K = int(sys.argv[3]); starts = int(sys.argv[4]); rng = np.random.default_rng(int(sys.argv[5]))
n = 2*3*r*2; nq = 2*K*3
def P_of(x):
    Z = torch.complex(x[:n//2], x[n//2:]).reshape(2, 3, r)
    a = Z[:, :, :1]/torch.linalg.norm(Z[:, :, :1]); b = Z[:, :, 1:]/torch.linalg.norm(Z[:, :, 1:])
    return torch.cat([np.sqrt(1-eps)*a, np.sqrt(eps)*b], 2)
def Q_of(q): return orthT(torch.complex(q[:nq//2], q[nq//2:]).reshape(K, 3))
def inner(P, q0, ns=3):
    def f(y):
        q = torch.tensor(y, requires_grad=True); v = -VKT(P, Q_of(q)); v.backward(); return v.item(), np.nan_to_num(q.grad.numpy().copy())
    best = None
    for y0 in [q0] + [rng.standard_normal(nq) for _ in range(ns)]:
        o = minimize(f, y0, jac=True, method='L-BFGS-B', options={'gtol': 1e-12, 'maxiter': 3000})
        if best is None or o.fun < best.fun: best = o
    return best
st = {'q': rng.standard_normal(nq)}
def outer(x):
    xt = torch.tensor(x, requires_grad=True); P = P_of(xt)
    o = inner(P.detach(), st['q'], 1); st['q'] = o.x
    g = (VKT(P, Q_of(torch.tensor(o.x))) - lhsT(P))/(eps*TT(P))
    g.backward(); return g.item(), np.nan_to_num(xt.grad.numpy().copy())
best = 1e9
for s in range(starts):
    o = minimize(outer, rng.standard_normal(n), jac=True, method='L-BFGS-B', options={'maxiter': 300})
    x = torch.tensor(o.x); P = P_of(x); oi = inner(P, st['q'], 12); g = (-oi.fun - lhsT(P).item())/(eps*TT(P).item())
    print(f' start {s}: gap/(eps T) = {g:.5f}  sumC2 {lhsT(P).item():.5f} T {TT(P).item():.5f}', flush=True)
    if g < best: best = g; np.save(f'npT_{r}_{K}_{sys.argv[1]}.npy', P.numpy())
print('min gap/(eps T)', best)
