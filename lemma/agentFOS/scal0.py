# a=0 scalar test:  f = sum(1 - x_j y_j) + 1/4 sum sqrt(d_j d'_j) - 3/4 sqrt(e e') >= 0
# tau in region: sum tau <= 3, sum tau >= 1, d_j >= 0, tau_j >= 0
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(0)
def f(t, tp):
    d = 3 + 2*t - t.sum(); dp = 3 + 2*tp - tp.sum()
    e = t.sum() - 1; ep = tp.sum() - 1
    if min(d.min(), dp.min(), e, ep, t.min(), tp.min()) < 0 or t.sum() > 3 or tp.sum() > 3: return 9
    return np.sum(1 - np.sqrt(t*tp)) + 0.25*np.sum(np.sqrt(d*dp)) - 0.75*np.sqrt(e*ep)
best = 9
for _ in range(20000):
    t = rng.dirichlet(np.ones(3)) * rng.uniform(1, 3); tp = rng.dirichlet(np.ones(3)) * rng.uniform(1, 3)
    v = f(t, tp)
    if v < best: best = v; arg = (t, tp)
print(best, arg)
r = minimize(lambda z: f(np.abs(z[:3]), np.abs(z[3:])), np.concatenate(arg), method='Nelder-Mead', options=dict(maxiter=20000, fatol=1e-14, xatol=1e-12))
print(r.fun, np.abs(r.x))
