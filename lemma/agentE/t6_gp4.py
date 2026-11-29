import numpy as np
from lib import *
rng = np.random.default_rng(3)
LAM = (0.0, 2/3, 1/3)   # placeholder (not a qutrit map); GP tested via G directly
for k in [0,1,2]:
    maps = [G] + [TF]*k + [F]*(4-k)
    v,x,y = altmin(maps, rng, starts=6, iters=400)
    print(f"G x TF^{k} x F^{4-k}: min {v:.3e}", flush=True)
