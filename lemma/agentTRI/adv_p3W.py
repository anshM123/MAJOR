"""Adversarial search for (P3*) near embedded OV-tight (W-class) rank-2 states plus leakage.
P = [sqrt(1-eps) A (2 cols), sqrt(eps) B (r-2 cols)], A initialised at a W-class state embedded in random F.
Objective (supP3 - sumC2)/(eps T).  usage: adv_p3W.py eps r starts seed"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
eps = float(sys.argv[1]); r = int(sys.argv[2]); S = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4]))
n = 2*3*r*2; E3 = torch.eye(3, dtype=torch.complex128)
def lhsT(Mt): return sum(CnT(Mt, E3[c])**2 for c in range(3))
def P_of(x):
    Z = torch.complex(x[:n//2], x[n//2:]).reshape(2, 3, r)
    a = Z[:, :, :2]/torch.linalg.norm(Z[:, :, :2]); b = Z[:, :, 2:]/torch.linalg.norm(Z[:, :, 2:])
    return torch.cat([np.sqrt(1-eps)*a, np.sqrt(eps)*b], 2)
def TT(P):
    M = torch.einsum('lac,mac->lm', P, P.conj()); return 4*torch.real(M[0, 0]*M[1, 1]-M[0, 1]*M[1, 0])
def inner(P, n0, ns):
    Mt = MmatsT(P); best = None
    def f(y):
        q = torch.tensor(y, requires_grad=True); v = -P3(P, Mt, torch.complex(q[:3], q[3:])); v.backward()
        return v.item(), np.nan_to_num(q.grad.numpy().copy())
    for y0 in ([n0] if n0 is not None else []) + [rng.standard_normal(6) for _ in range(ns)]:
        o = minimize(f, y0, jac=True, method='L-BFGS-B', options={'gtol': 1e-12, 'maxiter': 2000})
        if best is None or o.fun < best.fun: best = o
    return best
st = {'n': None}
def outer(x):
    xt = torch.tensor(x, requires_grad=True); P = P_of(xt)
    o = inner(P.detach(), st['n'], 2); st['n'] = o.x
    Mt = MmatsT(P); g = (P3(P, Mt, torch.complex(torch.tensor(o.x[:3]), torch.tensor(o.x[3:]))) - lhsT(Mt))/(eps*TT(P))
    g.backward(); return g.item(), np.nan_to_num(xt.grad.numpy().copy())
def Winit():
    a, b, c = rng.random(3) + 0.1; psi = np.zeros((2, 2, 2), complex); psi[1, 0, 0] = a; psi[0, 1, 0] = b; psi[0, 0, 1] = c
    U = np.linalg.qr(rng.standard_normal((2, 2)) + 1j*rng.standard_normal((2, 2)))[0]
    F = np.linalg.qr(rng.standard_normal((3, 2)) + 1j*rng.standard_normal((3, 2)))[0]
    A = np.einsum('ml,lbc,ab->mac', U, psi, F); B = rng.standard_normal((2, 3, r-2)) + 1j*rng.standard_normal((2, 3, r-2))
    Z = np.concatenate([A, B], 2); return np.concatenate([Z.real.ravel(), Z.imag.ravel()])
best = 1e9
for s in range(S):
    st['n'] = None; x0 = Winit()
    P0 = P_of(torch.tensor(x0)); o0 = inner(P0, None, 16); Mt0 = MmatsT(P0)
    g0 = (-o0.fun - lhsT(Mt0).item())/(eps*TT(P0).item())
    o = minimize(outer, x0, jac=True, method='L-BFGS-B', options={'maxiter': 200})
    P = P_of(torch.tensor(o.x)); oi = inner(P, st['n'], 24); Mt = MmatsT(P)
    L = lhsT(Mt).item(); g = (-oi.fun - L)/(eps*TT(P).item())
    print(f' start {s}: init g {g0:.5f} -> final (supP3-sumC2)/(eps T) = {g:.5f}  sumC2 {L:.5f} T {TT(P).item():.5f}  Cpl {[round(conc(P.numpy(),p),4) for p in PL]}', flush=True)
    if g < best: best = g; np.save(f'p3W_{r}_{sys.argv[1]}_{sys.argv[4]}.npy', P.numpy())
print('min', best)
