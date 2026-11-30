import sys, numpy as np
from scipy.optimize import minimize
from bonlib import My
fn, n, d, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; D = d**n
z = np.load(fn); x0 = z[:D]; y0 = z[D:]
def f(v):
    x = v[:D]+1j*v[D:2*D]; y = v[2*D:3*D]+1j*v[3*D:]
    a = np.vdot(x,x).real; b = np.vdot(y,y).real
    gx = My(y, x, n, d); val = np.vdot(x, gx).real/(a*b); gy = My(x, y, n, d)
    Gx = 2*gx/(a*b) - 2*val*x/a; Gy = 2*gy/(a*b) - 2*val*y/b
    return -val, -np.concatenate([Gx.real, Gx.imag, Gy.real, Gy.imag])
v0 = np.concatenate([x0.real, x0.imag, y0.real, y0.imag])
r = minimize(f, v0, jac=True, method='L-BFGS-B', options={'maxiter':20000, 'gtol':1e-12, 'ftol':1e-16})
v = r.x; x = v[:D]+1j*v[D:2*D]; y = v[2*D:3*D]+1j*v[3*D:]
np.save(out, np.concatenate([x/np.linalg.norm(x), y/np.linalg.norm(y)]))
print(f"polished n={n} d={d}: S1-S2 = {-r.fun:.10f}  nit {r.nit}  grad {np.linalg.norm(r.jac):.2e}")
