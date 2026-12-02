"""Conjecture Q (qubits, any rank): K_n(rho) = sum_T (-lam)^|T| p_T >= (1+t) Tr rho^2 - t,  Tr rho = 1.
Also the same for d=3 at rank 2 (T1 form). usage: conjQ.py n d r nst"""
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
from scipy.optimize import minimize
n, d, r, nst = map(int, sys.argv[1:5]); t = 2 / 3; lam = 1 + 2 * t; D = d ** n
z = torch.tensor([(-lam) ** k for k in range(n + 1)])
def val(x):
    V = torch.complex(x[:D * r], x[D * r:]).reshape(D, r); V = V / (V.abs() ** 2).sum().sqrt()
    P = agg(pattern(V, n, d), n); pur = sum(((-1) ** k) * P[k] for k in range(n + 1))
    return (z * P).sum() - (1 + t) * pur + t
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = val(xt); v.backward(); return v.item(), xt.grad.numpy().copy()
rng = np.random.default_rng(5)
res = [minimize(fg, rng.standard_normal(2 * D * r), jac=True, method='L-BFGS-B', options={'maxiter': 4000}) for _ in range(nst)]
b = min(res, key=lambda q: q.fun)
x = torch.tensor(b.x); V = torch.complex(x[:D * r], x[D * r:]).reshape(D, r); V = V / (V.abs() ** 2).sum().sqrt()
ev = torch.linalg.eigvalsh(V @ V.conj().T).numpy()[::-1][:4]
print(f'Q-form n={n} d={d} rank<={r}: min K-(1+t)Tr rho^2+t = {b.fun:+.3e}  top eigs {ev.round(4)}', flush=True)
