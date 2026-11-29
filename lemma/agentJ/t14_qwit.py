"""Save qubit-old witnesses for lambda_-: minimize s + lam*c1 at lam = lambda_- - 0.02, inspect."""
import numpy as np, sys
from qlib import *
n = int(sys.argv[1]); lam = float(sys.argv[2]); rng = np.random.default_rng(10 + n)
dims = (2,) * n + (3,); N = n + 1; m = int(np.prod(dims))
v, p = minimize_form(dims, {n: (-0.5, lam, 1.0)}, rng, starts=4)
np.save('qwit_n%d.npy' % n, p)
x = p[:m].reshape(dims); y = p[m:].reshape(dims)
X = np.stack([x.ravel(), y.ravel()]); U, S, Vt = np.linalg.svd(X, full_matrices=False)
u, w = Vt[0].reshape(dims), Vt[1].reshape(dims)
J = np.multiply.outer(u, w) - np.multiply.outer(w, u)
J /= np.sqrt(np.sum(J * J))
print('n', n, 'lam', lam, 'val', v)
for s in range(N):
    Mu = np.moveaxis(u, s, 0).reshape(dims[s], -1); Mw = np.moveaxis(w, s, 0).reshape(dims[s], -1)
    print('  site', s, 'local spec', np.round(np.linalg.eigvalsh(Mu @ Mu.T + Mw @ Mw.T), 4))
z = (u + 1j * w).ravel()
print('  |z^T z| =', abs(z @ z), ' (should be 0 if isotropic gauge)')
