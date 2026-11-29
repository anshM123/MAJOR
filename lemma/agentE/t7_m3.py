import numpy as np
from lib import *
rng = np.random.default_rng(9)
for k in [2,3]:
    v,x,y = altmin([TF, ('anc',k)], rng, starts=20, iters=1000)
    print(f"min lambda_min (TF x id_{k}) = {v:.6f}   (-1/18={-1/18:.6f}, -1/24={-1/24:.6f})")
