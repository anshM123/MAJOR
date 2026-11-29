import numpy as np, sys
from qlib import *
n = int(sys.argv[1]); rng = np.random.default_rng(1)
dims = (3,) * (n + 1)
for g in [(1, 1, 1), (3, 0, 0), (0, 1.5, 1.5), (2, 0.5, 0.5), (0.5, 1.25, 1.25), (0, 0, 1), (0, 1, 1), (1, 1, 0), (4, 0, 0), (4, 4, 0), (4, 4, 4), (0, 0, 0)]:
    v = minimize_formG(dims, g, rng, starts=4 if n < 3 else 2)[0]
    print(f'n={n} G=diag{g}: min = {v:+.4e}', flush=True)
