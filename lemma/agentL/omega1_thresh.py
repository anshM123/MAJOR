import numpy as np, sys
from scipy.optimize import minimize, minimize_scalar
from omega1 import lam
from sdp import params
d = int(sys.argv[1]); n = 1
u = np.eye(d).reshape(-1); D = len(u)
def worst(alpha, b, restarts=6):
    p = params(d, alpha, b); rng = np.random.default_rng(1); best = np.inf
    f = lambda x: lam((x[:D]+1j*x[D:])/np.linalg.norm(x), u, d, n, p)
    for r in range(restarts):
        best = min(best, minimize(f, rng.normal(size=2*D), method='L-BFGS-B').fun)
    return best
def g(alpha):
    r = minimize_scalar(lambda b: -worst(alpha, b), bounds=(-1, alpha-1e-4), method='bounded', options={'xatol': 1e-3})
    return -r.fun, r.x
lo, hi = -0.05, -0.5
for it in range(14):
    mid = (lo+hi)/2; v, b = g(mid)
    print("alpha=%.5f max_b min_z lam=%.3g b=%.4f" % (mid, v, b), flush=True)
    if v > -1e-6: lo = mid
    else: hi = mid
print("RESULT n=1 necessary-condition threshold d=%d: alpha_1=%.5f" % (d, lo))
