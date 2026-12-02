"""MON_{n,d}:  sum_T c(|T|) ((d-1) n + 2|T|) p_T >= 0 for rank-2 PSD C (c = c1 for T1, c2 for T2).  usage: mond.py n d nst which"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from shd import *
from scipy.optimize import minimize
n, d, nst, which = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; D = d ** n; t = 2 / 3
cf = c_T1 if which == 'T1' else (lambda k: c_T2(k, t))
wv = torch.tensor([cf(k) * ((d - 1) * n + 2 * k) for k in range(n + 1)])
def val(x):
    V = torch.complex(x[:2 * D], x[2 * D:]).reshape(D, 2)
    return (wv * agg(pattern(V, n, d), n)).sum() / ((V.abs() ** 2).sum()) ** 2
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = val(xt); v.backward(); return v.item(), xt.grad.numpy().copy()
rng = np.random.default_rng(3)
b = min((minimize(fg, rng.standard_normal(4 * D), jac=True, method='L-BFGS-B', options={'maxiter': 4000}) for _ in range(nst)), key=lambda q: q.fun)
# ratio form at GHZpm-type frames for reference
print(f'MON {which} n={n} d={d} rank 2: adversarial min = {b.fun:+.3e}', flush=True)
