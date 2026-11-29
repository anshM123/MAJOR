"""Dinkelbach at n qubit-old sites seeded by the (n-1) witness padded with a qubit site (old site 0) in state
cos(t)|0> + sin(t)|1> mixed with noise, to get past random-start failures."""
import numpy as np, sys
from qlib import *
n = int(sys.argv[1]); seedf = sys.argv[2]; lam = float(sys.argv[3])
rng = np.random.default_rng(77)
dims = (2,) * n + (3,); N = n + 1; m = int(np.prod(dims))
dprev = (2,) * (n - 1) + (3,); mp = int(np.prod(dprev))
q = np.load(seedf); xp = q[:mp].reshape(dprev); yp = q[mp:].reshape(dprev)
e = np.array([1.0, 0.0])
def sc(p):
    x = p[:m].reshape(dims); y = p[m:].reshape(dims)
    J = np.multiply.outer(x, y) - np.multiply.outer(y, x); J /= np.sqrt(np.sum(J * J))
    return form(J, N, (-0.5, 0, 1)), form(J, N, (0, 1, 0))
best_p = None; bestlam = lam
for trial in range(4):
    x0 = np.multiply.outer(e, xp); y0 = np.multiply.outer(e, yp)
    p0 = np.concatenate([x0.ravel(), y0.ravel()])
    p0 = p0 + 0.3 * np.linalg.norm(p0) / np.sqrt(2 * m) * rng.standard_normal(2 * m)
    lam_t = lam; pk = p0
    for it in range(6):
        v, p = minimize_form(dims, {n: (-0.5, lam_t, 1.0)}, rng, starts=1, p0=pk)
        s, c1 = sc(p)
        if v < -1e-12 and c1 > 0:
            lam_t = -s / c1; pk = p
        else:
            break
    print(f'trial {trial}: certified lambda_- >= {lam_t:.6f}', flush=True)
    if lam_t > bestlam: bestlam, best_p = lam_t, pk
if best_p is not None: np.save(f'dk_n{n}_d2.npy', best_p)
print('best', bestlam)
