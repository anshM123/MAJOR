"""Dinkelbach iteration for lambda_-(n) = sup_J -s(J)/c1(J) (c1>0), qubit or qutrit old sites.
Each iterate J_k is an explicit certificate lambda_- >= -s(J_k)/c1(J_k)."""
import numpy as np, sys
from qlib import *
n = int(sys.argv[1]); dold = int(sys.argv[2]); lam = float(sys.argv[3]); starts = int(sys.argv[4])
rng = np.random.default_rng(1000 + n)
dims = (dold,) * n + (3,); N = n + 1; m = int(np.prod(dims))
def sc(p):
    x = p[:m].reshape(dims); y = p[m:].reshape(dims)
    J = np.multiply.outer(x, y) - np.multiply.outer(y, x); J /= np.sqrt(np.sum(J * J))
    s = form(J, N, (-0.5, 0, 1)); c1 = form(J, N, (0, 1, 0)); return s, c1
best_p = None
for it in range(8):
    v, p = minimize_form(dims, {n: (-0.5, lam, 1.0)}, rng, starts=starts if it == 0 else 2, p0=best_p)
    s, c1 = sc(p)
    if v < -1e-12 and c1 > 0:
        lam = -s / c1; best_p = p
        print(f'it {it}: certified lambda_- >= {lam:.6f}  (s={s:.5f}, c1={c1:.5f})', flush=True)
    else:
        print(f'it {it}: no improvement (min {v:.3e})', flush=True); break
if best_p is not None: np.save(f'dk_n{n}_d{dold}.npy', best_p)
