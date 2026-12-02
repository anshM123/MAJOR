"""Adversarial: maximise sum_pi C^2(rho^pi) / V_X(rho), X = 2 (two-outcome) or 3 (bases).  usage: adv3.py X starts seed rank"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from tlib import conc, comp, planes, orth
torch.set_default_dtype(torch.float64); d = 3
X, starts, seed, rk = map(int, sys.argv[1:5]); rng = np.random.default_rng(seed); D = 6
def svec(M): return torch.real(M[0, 0] + M[1, 1]), torch.stack([2*torch.real(M[0, 1]), -2*torch.imag(M[0, 1]), torch.real(M[0, 0] - M[1, 1])])
def var(r, q):
    R4 = r.reshape(2, d, 2, d)
    if X == 2:
        e = torch.complex(q[:3], q[3:]); e = e/torch.sqrt(torch.sum(torch.abs(e)**2))
        M = torch.einsum('a,lamb,b->lm', e, R4, e.conj()); M2 = torch.einsum('lama->lm', R4) - M
        (p1, s1), (p2, s2) = svec(M), svec(M2)
        return torch.sum((p2*s1 - p1*s2)**2)/(p1*p2*(p1 + p2))
    Q = orth(torch.complex(q[:9], q[9:]).reshape(3, 3))
    M = torch.einsum('ka,lamb,kb->klm', Q, R4, Q.conj())
    p = torch.real(M[:, 0, 0] + M[:, 1, 1])
    s = torch.stack([2*torch.real(M[:, 0, 1]), -2*torch.imag(M[:, 0, 1]), torch.real(M[:, 0, 0] - M[:, 1, 1])], 1)
    a = s.sum(0); return torch.sum((s - p[:, None]*a[None, :])**2/p[:, None])
nq = 6 if X == 2 else 18
def inner(r, q0, ns=3):
    def f(x):
        p = torch.tensor(x, requires_grad=True); v = -var(r, p); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
    best = None
    for x0 in [q0] + [rng.standard_normal(nq) for _ in range(ns)]:
        o = minimize(f, x0, jac=True, method='L-BFGS-B')
        if best is None or o.fun < best.fun: best = o
    return best
def rho_of(g):
    G = torch.complex(g[:D*rk], g[D*rk:]).reshape(D, rk); r = G @ G.conj().T; return r/torch.real(torch.trace(r))
def L_of(r): return sum(conc(comp(r, d, p))**2 for p in planes(d))
st = {'q': rng.standard_normal(nq)}
def outer(x):
    g = torch.tensor(x, requires_grad=True); r = rho_of(g)
    o = inner(r.detach(), st['q'], 1); st['q'] = o.x
    F = L_of(r)/(var(r, torch.tensor(o.x)) + 1e-12); (-F).backward(); return -F.item(), np.nan_to_num(g.grad.numpy().copy())
best = 0
for s in range(starts):
    o = minimize(outer, rng.standard_normal(2*D*rk), jac=True, method='L-BFGS-B', options={'maxiter': 300})
    r = rho_of(torch.tensor(o.x)).detach(); oi = inner(r, st['q'], 10); F = (L_of(r)/(-oi.fun)).item()
    best = max(best, F); print(f' start {s}: ratio sumC2/V{X} = {F:.6f}  eig {np.round(np.linalg.eigvalsh(r.numpy()), 3)}', flush=True)
    np.save(f'adv3_{X}_{rk}_{s}.npy', r.numpy())
print('max ratio', best)
