"""Find near-minimisers of MP2 at m=2 (qubit reference), save outputs Z=(id x F x F)(xx*)."""
import numpy as np
from lib import *
rng = np.random.default_rng(5)
res = {}
for name, maps in [("TFTF", [('anc',2), TF, TF]), ("TFF", [('anc',2), TF, F]), ("FF_TR", None)]:
    if maps is None: continue
    best = altmin(maps, rng, starts=30, iters=2000)
    v, x, y = best
    print(name, v)
    np.save(f"mp2_{name}_x.npy", x)
