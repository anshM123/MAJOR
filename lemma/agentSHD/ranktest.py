import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
from scipy.optimize import minimize
t = 2/3
n, d, r, nst, which = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
cf = c_T1 if which == 'T1' else (lambda k: c_T2(k, t))
cvec = None
def val(x):
    V = torch.complex(x[:d**n*r], x[d**n*r:]).reshape(d**n, r)
    p = pattern(V, n, d); P = agg(p, n)
    tr = (V.abs()**2).sum()
    return (cvec * P).sum() / tr ** 2
cvec = torch.tensor([cf(k) for k in range(n + 1)])
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = val(xt); v.backward(); return v.item(), xt.grad.numpy().copy()
rng = np.random.default_rng(int(sys.argv[6]) if len(sys.argv) > 6 else 0)
best = (9, None)
for s in range(nst):
    res = minimize(fg, rng.standard_normal(2 * d**n * r), jac=True, method='L-BFGS-B', options={'maxiter': 3000})
    if res.fun < best[0]: best = (res.fun, res.x)
x = best[1]; V = torch.complex(torch.tensor(x[:d**n*r]), torch.tensor(x[d**n*r:])).reshape(d**n, r)
ev = torch.linalg.eigvalsh(V @ V.conj().T)[-r:]
print(f'{which} n={n} d={d} rank<={r}: min Phi/(TrC)^2 = {best[0]:+.3e}; eigenvalues {ev.numpy().round(4)}')
