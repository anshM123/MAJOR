"""Find J at N=4 (n=3 old sites) maximizing -(c2-c0/6)/c1 with c1>0, i.e. the lambda_- witness.
Approach: minimize (c2-c0/6) + lam*c1 at lam slightly below lambda_-; inspect the minimizer."""
import numpy as np, sys
from jlib import *
rng = np.random.default_rng(11)
n = 3; N = 4; m = 3 ** N
lam = float(sys.argv[1]) if len(sys.argv) > 1 else 0.2
best = min_wedge(N, [WB] * n + [(-0.5, lam, 1.0)], rng, starts=6)
v, p = best
x = p[:m].reshape((3,) * N); y = p[m:].reshape((3,) * N)
J = wedge(x, y, N); J /= np.sqrt(np.sum(J * J))
c = {k: qform(J, N, [WB] * n + [w]) for k, w in [('c0/3', (1, 0, 0)), ('c1', (0, 1, 0)), ('c2', (0, 0, 1))]}
print('lam', lam, 'min', v, c, 'Q_4*4=', qform(J, N))
np.save('wit_lam%.3f.npy' % lam, p)
# local spectra of x and y (reduced density of z = x+iy)
xx, yy = x / np.linalg.norm(x), y
for s in range(N):
    M = np.moveaxis(J, [s, N + s], [0, 1]).reshape(9, -1)
    print('site', s, 'sv of site-s unfolding:', np.round(np.linalg.svd(np.moveaxis(x, s, 0).reshape(3, -1), compute_uv=False), 4),
          np.round(np.linalg.svd(np.moveaxis(y, s, 0).reshape(3, -1), compute_uv=False), 4))
