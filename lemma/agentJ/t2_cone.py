"""Map the cone C_n of last-site weights beta = (b0,b1,b2) (trace, antisym, sym0) with
q^{B^n (x) beta}(x^y) >= 0 for all real x,y; n old sites with the Werner weight B=(-1/2,1,1)."""
import numpy as np, sys
from jlib import *
rng = np.random.default_rng(0)
n = int(sys.argv[1])
N = n + 1
# boundary: for each direction (b0, b2) on circle, find b1* = min b1 s.t. positive.
# P(beta) is linear in beta: val(beta) = b0 k0 + b1 k1 + b2 k2 with k = (c0/3, c1, c2) of J.
# so b1* = max_J -(b0 k0 + b2 k2)/k1 if k1>0 always... just do bisection using min_wedge.
def minval(beta):
    return min_wedge(N, [WB] * n + [beta], rng, starts=6)[0]
for (b0, b2) in [(-0.5, 1), (-1, 1), (-2, 1), (0, 1), (1, 1), (-0.5, 0), (-1, 0), (1, 0), (0, -1), (1, -1), (2, -1), (-1, 2), (-0.25, 1)]:
    lo, hi = -5.0, 20.0
    if minval((b0, hi, b2)) < -1e-9:
        print(b0, b2, 'b1* > 20'); continue
    for it in range(30):
        mid = (lo + hi) / 2
        if minval((b0, mid, b2)) >= -1e-10: hi = mid
        else: lo = mid
    print(f'n={n} (b0,b2)=({b0},{b2})  b1* = {hi:.6f}', flush=True)
