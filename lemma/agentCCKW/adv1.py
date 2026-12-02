"""Adversarial test of the one-step lemma (*):  LHS(rho) <= T(rho) - R(rho)  for rho on L(2) x B(d).
mode A: LHS = sum_pi C(rho^pi)^2 ; mode B: LHS = sum_pi lambda_1(rho^pi)^2.
usage: python3 -I adv1.py d mode starts seed [K] [rank]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from tlib import *
d = int(sys.argv[1]); mode = sys.argv[2]; starts = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4]))
K = int(sys.argv[5]) if len(sys.argv) > 5 else d*d; rk = int(sys.argv[6]) if len(sys.argv) > 6 else 2*d
D = 2*d
ratio = mode.endswith('r'); mode = mode[0]
def rho_of(g):
    G = torch.complex(g[:D*rk], g[D*rk:]).reshape(D, rk); r = G @ G.conj().T; return r/torch.real(torch.trace(r))
def L_of(r):
    if mode == 'A': return sum(conc(comp(r, d, p))**2 for p in planes(d))
    if mode == 'B': return sum(lam(comp(r, d, p))[0]**2 for p in planes(d))
    out = 0
    for p in planes(d):
        l = lam(comp(r, d, p)); q = l[0]**2 - l[1]**2 - l[2]**2 - l[3]**2
        out = out + (torch.clamp(q, min=0) if mode == 'D' else q)
    return out
def inner(r, q0):
    def f(x):
        p = torch.tensor(x, requires_grad=True); Q = orth(torch.complex(p[:K*d], p[K*d:]).reshape(K, d))
        v = Rval(r, d, Q); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
    best = None
    for x0 in [q0, rng.standard_normal(2*K*d)]:
        o = minimize(f, x0, jac=True, method='L-BFGS-B', options={'maxiter': 500})
        if best is None or o.fun < best.fun: best = o
    return best.x, best.fun
state = {'q': rng.standard_normal(2*K*d)}
def outer(x):
    g = torch.tensor(x, requires_grad=True); r = rho_of(g)
    qx, _ = inner(r.detach(), state['q']); state['q'] = qx
    q = torch.tensor(qx); Q = orth(torch.complex(q[:K*d], q[K*d:]).reshape(K, d))
    F = L_of(r) - Tval(r, d) + Rval(r, d, Q)   # want max F; violation if > 0
    if ratio: F = L_of(r)/(Tval(r, d) - Rval(r, d, Q) + 1e-9)
    (-F).backward(); return -F.item(), np.nan_to_num(g.grad.numpy().copy())
best = -9
for s in range(starts):
    o = minimize(outer, rng.standard_normal(2*D*rk), jac=True, method='L-BFGS-B', options={'maxiter': 150})
    r = rho_of(torch.tensor(o.x)).detach()
    # careful re-evaluation of R with many starts
    Rb = min(inner(r, state['q'])[1] for _ in range(3))
    F = (L_of(r) - Tval(r, d) + Rb).item()
    if ratio: F = (L_of(r)/(Tval(r, d) - Rb)).item()
    best = max(best, F); print(f' start {s}: F (diff or ratio) = {F:.3e}  (LHS {L_of(r).item():.4f}, T {Tval(r,d).item():.4f})', flush=True)
    np.save(f'adv1_{d}_{mode}_{s}.npy', r.numpy()) if F > -1e-3 else None
print(f'd={d} mode={mode}: max (LHS - V) = {best:.3e}')
