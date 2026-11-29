import numpy as np, sys
from lib import *
from dps import dps
rng = np.random.default_rng(11)
# collect several MP2 minimisers for (id x TF x TF) and test separability of Z = (id x F x F)(xx*)
for trial in range(6):
    v, x, y = altmin([('anc',2), TF, TF], rng, starts=1, iters=3000)
    Z = apply([('anc',2), F, F], np.outer(x, x.conj()))
    Zpt = apply([('anc',2), TF, TF], np.outer(x, x.conj()))
    # Schmidt coefficients of x across R|rest
    s = np.linalg.svd(x.reshape(2, 9), compute_uv=False)
    for k in [2, 3]:
        tt, st = dps(Z, 9, k=k)
        print(f"trial {trial} mp2val {v:.2e} schmidt {np.round(s,3)} k={k}: max noise needed t*={tt} ({st})", flush=True)
