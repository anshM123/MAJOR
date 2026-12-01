"""lower boundary of the n=3 valid region (x2,x3): for x2 on a grid, find the smallest valid x3 by bisection,
and print the G-vector of the operator that kills x3 slightly below the boundary."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
import numpy as np
from hull import support, Gvec
from fams import families
rng = np.random.default_rng(8); n = 3
seeds = list(families(n).values())
def mv(x2, x3):
    val, C = support(np.array([1, 3, x2, x3]), n, seeds, 2, rng); return val, C
for x2 in (1.0, 2.0, 3.0, 5.0, 7.0, 8.0, 9.0):
    lo, hi = -40.0, 3*x2   # x3=3*x2 is valid (segment traceCS--endpoint) for 1<=x2<=9
    for _ in range(13):
        mid = (lo+hi)/2
        if mv(x2, mid)[0] >= -1e-7: hi = mid
        else: lo = mid
    val, C = mv(x2, lo)
    G = Gvec(C, n); sv = np.linalg.svd(C, compute_uv=False)
    print(f"x2={x2}: min valid x3 = {hi:.4f}; killer below: G={np.round(G,4)} sv={np.round(sv[:2]/sv[0],3)}", flush=True)
