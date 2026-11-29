import numpy as np, sys
from jlib import *
rng = np.random.default_rng(5)
n = 3; N = 4
def mv(lam):
    return min_wedge(N, [WB] * n + [(-0.5, lam, 1.0)], rng, starts=3)[0]
lo, hi = 1.0, 4.0
print('at 4:', mv(4.0), flush=True)
for it in range(12):
    m = (lo + hi) / 2; v = mv(m)
    print(m, v, flush=True)
    if v >= -1e-9: lo = m
    else: hi = m
print('lambda_+(3) in', lo, hi)
lo, hi = -2.0, 1.0
print('at -2:', mv(-2.0), flush=True)
for it in range(12):
    m = (lo + hi) / 2; v = mv(m)
    print(m, v, flush=True)
    if v >= -1e-9: hi = m
    else: lo = m
print('lambda_-(3) in', lo, hi)
