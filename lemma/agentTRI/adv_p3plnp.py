"""Adversarial near-pure search for (P3*_plane: n restricted to coordinate planes): minimise (sup_n P3(n) - sumC2)/(eps T), sigma = (1-eps) psi psi^+ + eps Delta.
usage: adv_p3np.py eps r starts seed"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
eps = float(sys.argv[1]); r = int(sys.argv[2]); S = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4]))
n = 2*3*r*2
E3 = torch.eye(3, dtype=torch.complex128)
def lhsT(Mt): return sum(CnT(Mt, E3[c])**2 for c in range(3))
def P_of(x):
    Z = torch.complex(x[:n//2], x[n//2:]).reshape(2, 3, r)
    a = Z[:, :, :1]/torch.linalg.norm(Z[:, :, :1]); b = Z[:, :, 1:]/torch.linalg.norm(Z[:, :, 1:])
    return torch.cat([np.sqrt(1-eps)*a, np.sqrt(eps)*b], 2)
def TT(P):
    M = torch.einsum('lac,mac->lm', P, P.conj()); return 4*torch.real(M[0, 0]*M[1, 1]-M[0, 1]*M[1, 0])
def nvec(q, pl):
    a, b = PL[pl]; z = torch.zeros(3, dtype=torch.complex128)
    return z.index_put((torch.tensor([a]),), torch.complex(q[0:1], q[1:2])).index_put((torch.tensor([b]),), torch.complex(q[2:3], q[3:4]))
def inner(P, n0, ns):
    Mt = MmatsT(P); best = None
    for pl in range(3):
        def f(y):
            q = torch.tensor(y, requires_grad=True); v = -P3(P, Mt, nvec(q, pl)); v.backward()
            return v.item(), np.nan_to_num(q.grad.numpy().copy())
        for y0 in ([n0[0]] if (n0 is not None and n0[1] == pl) else []) + [rng.standard_normal(4) for _ in range(ns)]:
            o = minimize(f, y0, jac=True, method='L-BFGS-B', options={'gtol': 1e-12, 'maxiter': 2000})
            if best is None or o.fun < best[0].fun: best = (o, pl)
    o, pl = best; o.x = (o.x, pl); return o
st = {'n': None}
def outer(x):
    xt = torch.tensor(x, requires_grad=True); P = P_of(xt)
    o = inner(P.detach(), st['n'], 2); st['n'] = o.x
    Mt = MmatsT(P); g = (P3(P, Mt, nvec(torch.tensor(o.x[0]), o.x[1])) - lhsT(Mt))/(eps*TT(P))
    g.backward(); return g.item(), np.nan_to_num(xt.grad.numpy().copy())
x0f = None
if len(sys.argv) > 5:
    Pf = np.load(sys.argv[5]); x0f = np.concatenate([Pf.real.ravel(), Pf.imag.ravel()])
best = 1e9
for s in range(S):
    st['n'] = None
    xs = x0f + 0.02*s*rng.standard_normal(n) if x0f is not None else rng.standard_normal(n)
    o = minimize(outer, xs, jac=True, method='L-BFGS-B', options={'maxiter': 250})
    P = P_of(torch.tensor(o.x)); oi = inner(P, st['n'], 8); Mt = MmatsT(P)
    L = lhsT(Mt).item(); g = (-oi.fun - L)/(eps*TT(P).item())
    print(f' start {s}: (supP3pl-sumC2)/(eps T) = {g:.5f}  sumC2 {L:.5f} T {TT(P).item():.5f}  Cpl {[round(conc(P.numpy(),p),4) for p in PL]}', flush=True)
    if g < best: best = g; np.save(f'p3plnp_{r}_{sys.argv[1]}_{sys.argv[4]}.npy', P.numpy())
print('min', best)
