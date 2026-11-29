import numpy as np, sys
from qlib import *
n = int(sys.argv[1]); rng = np.random.default_rng(2)
dims = (3,) * (n + 1)
for g in [(-0.1, 1, 1), (-0.1, 4, 4), (5, 1, 1), (4.5, 0, 0), (-0.05, 0, 0), (4.2, 4, 4)]:
    v = minimize_formG(dims, g, rng, starts=5)[0]
    print(f'n={n} G=diag{g}: min = {v:+.4e}', flush=True)
