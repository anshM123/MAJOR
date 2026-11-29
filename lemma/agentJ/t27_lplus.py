"""Dinkelbach for lambda_+(n) = inf_{c1<0} s/(-c1), qutrit (or qubit) old sites, seeded by the exact n=2 witness padded."""
import numpy as np, sys
from qlib import *
n = int(sys.argv[1]); dold = int(sys.argv[2]); starts = int(sys.argv[3]); rng = np.random.default_rng(31 + n)
dims = (dold,) * n + (3,); N = n + 1; m = int(np.prod(dims))
def sc(p):
    x = p[:m].reshape(dims); y = p[m:].reshape(dims)
    J = np.multiply.outer(x, y) - np.multiply.outer(y, x); J /= np.sqrt(np.sum(J * J))
    return form(J, N, (-0.5, 0, 1)), form(J, N, (0, 1, 0))
lam = 4.0 if dold == 3 else 6.0
best = None
for trial in range(starts):
    v, p = minimize_form(dims, {n: (-0.5, lam + 0.05, 1.0)}, rng, starts=1)
    s, c1 = sc(p)
    if c1 < 0 and s / (-c1) < lam - 1e-9:
        lam = s / (-c1); best = p; print('trial', trial, 'lambda_+ <=', lam, flush=True)
    else:
        print('trial', trial, 'no improvement; ratio', s / (-c1) if c1 < 0 else None, flush=True)
print('final lambda_+ <=', lam)
