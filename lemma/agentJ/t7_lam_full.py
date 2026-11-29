"""lambda_- and lambda_+ for qutrit old sites at given n via bisection (few starts)."""
import numpy as np, sys
from qlib import *
n = int(sys.argv[1]); rng = np.random.default_rng(100 + n)
dims = (3,) * (n + 1)
st = int(sys.argv[2]) if len(sys.argv) > 2 else 3
def mv(lam): return minimize_form(dims, {n: (-0.5, lam, 1.0)}, rng, starts=st, iters=3000)[0]
lo, hi = 0.0, 1.0
for it in range(int(sys.argv[3]) if len(sys.argv) > 3 else 10):
    m = (lo + hi) / 2; v = mv(m)
    print(m, v, flush=True)
    if v >= -1e-10: hi = m
    else: lo = m
print(f'n={n} lambda_- in [{lo:.5f},{hi:.5f}]', flush=True)
