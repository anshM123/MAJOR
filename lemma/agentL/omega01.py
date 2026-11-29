"""n=1 necessary condition evaluated at z=|0,1> (the numerically worst direction: rank-one nilpotent Z)."""
import numpy as np, sys
from scipy.optimize import minimize_scalar, brentq
from omega1 import Cn
from sdp import params
def lam01(d, a, b, c, e):
    u = np.eye(d).reshape(-1); z = np.zeros(d*d); z[1] = 1
    p = (a, b, c, e)
    G = np.block([[Cn(np.outer(u, u), d, 1, *p), Cn(np.outer(z, u), d, 1, *p)],
                  [Cn(np.outer(u, z), d, 1, *p), Cn(np.outer(z, z), d, 1, *p)]])
    return np.linalg.eigvalsh((G+G.T)/2)[0]
def best(d, alpha):
    r = minimize_scalar(lambda b: -lam01(d, *params(d, alpha, b)), bounds=(-1, alpha-1e-6), method='bounded', options={'xatol': 1e-6})
    return -r.fun, r.x
for d in range(3, 13):
    f = lambda al: best(d, al)[0] + 1e-12
    a1 = brentq(f, -0.04, -0.6, xtol=1e-9)
    print("d=%2d  alpha_1(z=|01>) = %.6f   alpha*d = %.5f  b*=%.5f" % (d, a1, a1*d, best(d, a1)[1]))
