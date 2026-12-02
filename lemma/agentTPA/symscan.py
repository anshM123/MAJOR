"""threshold scan in t for symmetric TPA (P1): warm-started continuation + random restarts.
usage: python3 -I symscan.py m nrand real(0|1) t1 t2 ..."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, torch
from scipy.optimize import minimize
import symtpa as S
torch.set_default_dtype(torch.float64)
m, nr, REAL = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); ts = [float(eval(a)) for a in sys.argv[4:]]
rng = np.random.default_rng(m); x = None
for t in ts:
    Q = S.SymO1(m, t)
    def fg(z):
        p = torch.tensor(z, requires_grad=True); v = S.p1gap(Q, p, m, t, REAL); (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    n = 1 + (2 if REAL else 4) * (m + 1); best = (-1e9, None)
    starts = ([x] if x is not None else []) + [np.concatenate([[rng.uniform(0.3, 1.5)], rng.standard_normal(n - 1)]) for _ in range(nr)]
    for x0 in starts:
        r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 1500})
        if -r.fun > best[0]: best = (-r.fun, r.x)
    x = best[1]
    print(f'SYMSCAN m={m} t={t:.4f}: max P1 gap {best[0]:+.4e} theta={x[0] % np.pi:.3f}', flush=True)
