"""Continue Dinkelbach from a saved witness (same n), many iterations."""
import numpy as np, sys
from qlib import *
n = int(sys.argv[1]); f = sys.argv[2]; its = int(sys.argv[3])
dims = (2,) * n + (3,); N = n + 1; m = int(np.prod(dims)); rng = np.random.default_rng(5)
p = np.load(f)
def sc(p):
    x = p[:m].reshape(dims); y = p[m:].reshape(dims)
    J = np.multiply.outer(x, y) - np.multiply.outer(y, x); J /= np.sqrt(np.sum(J * J))
    return form(J, N, (-0.5, 0, 1)), form(J, N, (0, 1, 0))
s, c1 = sc(p); lam = -s / c1; print('start', lam, flush=True)
for it in range(its):
    v, q = minimize_form(dims, {n: (-0.5, lam, 1.0)}, rng, starts=1, p0=p, iters=6000)
    s, c1 = sc(q)
    if v < -1e-13 and c1 > 0:
        lam = -s / c1; p = q; print(f'it {it}: lambda_- >= {lam:.6f} (s={s:.2e}, c1={c1:.2e})', flush=True)
        np.save(f'dk_n{n}_d2.npy', p)
    else:
        print('stop', v); break
