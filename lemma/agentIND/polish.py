"""Polish near-minimisers of q_M over B_M (real strongly balanced rank-two projectors) to KKT points.
usage: python polish.py M iters file1.npy [file2.npy ...]   (or 'rand:k:seed' for k random starts)"""
import sys, time, os
import numpy as np
from indlib import *
M, iters = int(sys.argv[1]), int(sys.argv[2])
srcs = []
for a in sys.argv[3:]:
    if a.startswith('rand:'):
        _, k, sd = a.split(':'); rng = np.random.default_rng(int(sd))
        srcs += [(f"rand{sd}_{i}", rng.normal(size=(3 ** M, 2))) for i in range(int(k))]
    else:
        srcs.append((os.path.basename(a).replace('.npy', ''), np.load(a)))
for tag, X in srcs:
    t0 = time.time()
    X, q, gn = riemannian_min(X, M, iters=iters)
    print(f"M={M} {tag}: q = {q:.12f} (q/2 = {q/2:.10f})  |grad_tan| = {gn:.2e}  defect = {strong_defect(X, M):.1e}  ({time.time()-t0:.0f}s)", flush=True)
    np.save(f"min_M{M}_{tag}.npy", X)
