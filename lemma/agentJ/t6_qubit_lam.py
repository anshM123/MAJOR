"""lambda_-(n) with qubit old sites: last-site weights (-1/2, lam, 1); bisection."""
import numpy as np, sys
from qlib import *
n = int(sys.argv[1]); rng = np.random.default_rng(n)
dims = (2,) * n + (3,)
st = int(sys.argv[2]) if len(sys.argv) > 2 else 4
def mv(lam): return minimize_form(dims, {n: (-0.5, lam, 1.0)}, rng, starts=st)[0]
print('n', n, 'EP check (lam=1):', mv(1.0), flush=True)
lo, hi = -1.0, 1.0
for it in range(16):
    m = (lo + hi) / 2; v = mv(m)
    if v >= -1e-10: hi = m
    else: lo = m
print(f'n={n} qubit-old lambda_- in [{lo:.5f},{hi:.5f}]', flush=True)
