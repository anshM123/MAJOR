import numpy as np, sys
from scipy.optimize import minimize
from nlib import Kmap, mu
d, k, t = 2, 3, 0.5; m = d**k
def unpack(p):
    Z = (p[:2*m] + 1j*p[2*m:]).reshape(m, 2); Q, _ = np.linalg.qr(Z); return Q
def obj(p):
    Q = unpack(p); P = Q @ Q.conj().T; f = Q[:, 0]
    return np.real(np.vdot(f, Kmap(P, d, k, t) @ f)) - mu(k, t)
rng = np.random.default_rng(1)
r = minimize(obj, rng.standard_normal(4*m), method='L-BFGS-B', options={'maxiter': 3000, 'ftol': 1e-15, 'gtol': 1e-11})
Q = unpack(r.x); f, g = Q[:, 0], Q[:, 1]
T = lambda a, b: np.real(np.vdot(a, Kmap(np.outer(b, b.conj()), d, k, t) @ a))
print("val", r.fun, "T11", T(f, f), "T22", T(g, g), "T12", T(f, g), "mu", mu(k, t))
x, y = T(f,f)-mu(k,t), T(g,g)-mu(k,t); print("copositivity margin T12+sqrt(xy) =", T(f,g)+np.sqrt(x*y))
# Schmidt structure of f and g
for v, nm in ((f, 'f'), (g, 'g')):
    Tn = v.reshape((d,)*k)
    for i in range(k):
        M = np.moveaxis(Tn, i, 0).reshape(d, -1); print(nm, "site", i, "schmidt", np.round(np.linalg.svd(M, compute_uv=False)**2, 4))
