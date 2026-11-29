import numpy as np, sys
from qlib import *
n = int(sys.argv[1]); rng = np.random.default_rng(3)
dims = (3,) * (n + 1)
gs = eval(sys.argv[2])
for g in gs:
    v = minimize_formG(dims, g, rng, starts=5)[0]
    print(f'n={n} G=diag{g}: min = {v:+.4e}', flush=True)
