# maximize S1-S2 for x=y (pure), and for general x,y, via L-BFGS on unnormalized vectors (real/complex)
import sys, numpy as np
from scipy.optimize import minimize
from bonlib import *
n, d, starts, mode = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
D = d**n; rng = np.random.default_rng(int(sys.argv[5]) if len(sys.argv)>5 else 0)
def unpack(z, m):
    return [(z[2*k*D:(2*k+1)*D] + 1j*z[(2*k+1)*D:(2*k+2)*D]) for k in range(m)]
def f_same(z):
    (x,) = unpack(z,1); a = np.vdot(x,x).real
    g = My(x, x, n, d); v = np.vdot(x, g).real/a**2
    gx = 4*g/a**2 - 4*v*x/a
    return -v, -np.concatenate([gx.real, gx.imag])
def f_gen(z):
    x, y = unpack(z,2); a = np.vdot(x,x).real; b = np.vdot(y,y).real
    gx = My(y, x, n, d); v = np.vdot(x, gx).real/(a*b)
    gy = My(x, y, n, d)
    Gx = 2*gx/(a*b) - 2*v*x/a; Gy = 2*gy/(a*b) - 2*v*y/b
    return -v, -np.concatenate([Gx.real, Gx.imag, Gy.real, Gy.imag])
f, m = (f_same, 1) if mode == 'same' else (f_gen, 2)
best = -1e9
for s in range(starts):
    r = minimize(f, rng.standard_normal(2*m*D), jac=True, method='L-BFGS-B', options={'maxiter':5000,'gtol':1e-10})
    best = max(best, -r.fun); print(f"start {s}: {-r.fun:.8f}", flush=True)
    if -r.fun >= best: np.save(f"best_{mode}_{n}_{d}.npy", r.x)
print(f"{mode} n={n} d={d}: best {best:.8f}")
