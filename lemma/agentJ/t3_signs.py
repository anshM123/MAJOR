import numpy as np, sys
from jlib import *
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
n = int(sys.argv[1]); N = n + 1
tests = {'c1 (0,1,0)': (0, 1, 0), 'c2-c0/6 (-1/2,0,1)': (-0.5, 0, 1), 'c2 (0,0,1)': (0, 0, 1),
         'c0 (1,0,0)': (1, 0, 0), '-c0': (-1, 0, 0), 'EP (-1/2,1,1)': (-0.5, 1, 1)}
for name, b in tests.items():
    v, p = min_wedge(N, [WB] * n + [b], rng, starts=8 if n < 3 else 4)
    print(f'n={n}  {name:22s} min = {v:+.6e}', flush=True)
