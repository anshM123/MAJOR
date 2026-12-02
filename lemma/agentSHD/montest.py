"""Adversarial test of MON_n:  sum_k Delta_k A_k(rho) >= 0 for n-qubit states (any rank).  usage: montest.py n r nst"""
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
from scipy.optimize import minimize
from lp1 import mats
from mon import Delta
n, r, nst = map(int, sys.argv[1:4]); D = 2 ** n
MP, MB, MG = mats(n); MPi = torch.tensor(np.linalg.inv(MP))
dl = torch.tensor([float(Delta(n, k)) / 2 ** n for k in range(n + 1)])
def val(x):
    V = torch.complex(x[:D * r], x[D * r:]).reshape(D, r); V = V / (V.abs() ** 2).sum().sqrt()
    A = MPi @ agg(pattern(V, n, 2), n); return (dl * A).sum()
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = val(xt); v.backward(); return v.item(), xt.grad.numpy().copy()
rng = np.random.default_rng(7)
b = min((minimize(fg, rng.standard_normal(2 * D * r), jac=True, method='L-BFGS-B', options={'maxiter': 4000}) for _ in range(nst)), key=lambda q: q.fun)
print(f'MON n={n} rank<={r}: min = {b.fun:+.3e}', flush=True)
