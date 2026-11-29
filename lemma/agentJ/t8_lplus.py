import numpy as np, sys
from qlib import *
n = int(sys.argv[1]); lam = float(sys.argv[2]); rng = np.random.default_rng(7)
dims = (3,) * (n + 1); N = n + 1; m = 3 ** N
v, p = minimize_form(dims, {n: (-0.5, lam, 1.0)}, rng, starts=6)
x = p[:m].reshape(dims); y = p[m:].reshape(dims)
J = np.multiply.outer(x, y) - np.multiply.outer(y, x); J /= np.sqrt(np.sum(J * J))
c0 = 3 * form(J, N, (1, 0, 0)); c1 = form(J, N, (0, 1, 0)); c2 = form(J, N, (0, 0, 1))
print('val', v, 'c0', c0, 'c1', c1, 'c2', c2, 'ratio (c2-c0/6)/(-c1)', (c2 - c0 / 6) / (-c1))
# orthonormalize x,y in their plane
X = np.stack([x.ravel(), y.ravel()]); U, S, Vt = np.linalg.svd(X, full_matrices=False)
u, w = Vt[0].reshape(dims), Vt[1].reshape(dims)
for s in range(N):
    Mu = np.moveaxis(u, s, 0).reshape(3, -1); Mw = np.moveaxis(w, s, 0).reshape(3, -1)
    R = Mu @ Mu.T + Mw @ Mw.T
    print('site', s, 'local spectrum of P_x+P_y:', np.round(np.linalg.eigvalsh(R), 5))
np.save('lplus_n%d.npy' % n, p)
