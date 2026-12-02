"""Adversarial test of the stronger one-step lemma  Chat_{L|B}(rho_LB)^2 <= V(rho) = T - R,
Chat = convex roof of sqrt(4 det rho_L) (I-concurrence) over decompositions of rho_LB (K_C elements).
Ratio Chat_found^2 / V_found is an UPPER bound on the true ratio.  usage: adv2.py d starts seed [rank]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from tlib import *
d = int(sys.argv[1]); starts = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
rk = int(sys.argv[4]) if len(sys.argv) > 4 else 2*d; D = 2*d; K = d*d; KC = max(rk+2, 2*rk)
def rho_of(g):
    G = torch.complex(g[:D*rk], g[D*rk:]).reshape(D, rk); r = G @ G.conj().T; return r/torch.real(torch.trace(r)), G/torch.sqrt(torch.real(torch.trace(r)))
def chat(G, U):  # decomposition x_k = G U_k, U: rk x KC with U U^dag = I
    X = (G @ U).T.reshape(KC, 2, d)              # x_k as 2 x d (L x B)
    M = X @ X.conj().transpose(1, 2)              # rho_L of each x_k
    tr = torch.real(M[:, 0, 0] + M[:, 1, 1]); det = torch.real(M[:, 0, 0]*M[:, 1, 1] - M[:, 0, 1]*M[:, 1, 0])
    return torch.sum(torch.sqrt(torch.clamp(4*det, min=1e-20)))
def opt(fun, x0s, it=400):
    best = None
    for x0 in x0s:
        o = minimize(fun, x0, jac=True, method='L-BFGS-B', options={'maxiter': it})
        if best is None or o.fun < best.fun: best = o
    return best
def mkU(x): return orth(torch.complex(x[:KC*rk], x[KC*rk:]).reshape(KC, rk)).T
def mkQ(x): return orth(torch.complex(x[:K*d], x[K*d:]).reshape(K, d))
def inner_C(G, x0):
    def f(x):
        p = torch.tensor(x, requires_grad=True); v = chat(G, mkU(p)); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
    return opt(f, [x0, rng.standard_normal(2*KC*rk)])
def inner_R(r, x0):
    def f(x):
        p = torch.tensor(x, requires_grad=True); v = Rval(r, d, mkQ(p)); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
    return opt(f, [x0, rng.standard_normal(2*K*d)])
st = {'u': rng.standard_normal(2*KC*rk), 'q': rng.standard_normal(2*K*d)}
def outer(x):
    g = torch.tensor(x, requires_grad=True); r, G = rho_of(g)
    ou = inner_C(G.detach(), st['u']); st['u'] = ou.x; oq = inner_R(r.detach(), st['q']); st['q'] = oq.x
    F = chat(G, mkU(torch.tensor(ou.x)))**2 / (Tval(r, d) - Rval(r, d, mkQ(torch.tensor(oq.x))) + 1e-9)
    (-F).backward(); return -F.item(), np.nan_to_num(g.grad.numpy().copy())
best = 0
for s in range(starts):
    o = minimize(outer, rng.standard_normal(2*D*rk), jac=True, method='L-BFGS-B', options={'maxiter': 120})
    r, G = rho_of(torch.tensor(o.x)); r = r.detach(); G = G.detach()
    c = min(inner_C(G, st['u']).fun for _ in range(3)); R = min(inner_R(r, st['q']).fun for _ in range(3))
    F = c**2/(Tval(r, d).item() - R)
    best = max(best, F); print(f' start {s}: ratio Chat^2/V <= {F:.6f}  (Chat^2 {c**2:.4f}, T {Tval(r,d).item():.4f}, eig {np.round(np.linalg.eigvalsh(r.numpy()),3)})', flush=True)
    np.save(f'adv2_{d}_{rk}_{s}.npy', r.numpy())
print(f'd={d} rank={rk}: max ratio <= {best:.6f}')
