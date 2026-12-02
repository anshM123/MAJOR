# scalar test with local Bloch lengths: f = sum(1 - |a||a'| - sqrt(tau tau')) + 2 sum D D' - 6 X X'
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(0)
def comp(t, a2):
    m = t - a2; M = m.sum()
    return (3 + 2*m - M)/8, (M - 1)/8
def f(z):
    t, a, tp, ap = np.abs(z[0:3]), np.abs(z[3:6]), np.abs(z[6:9]), np.abs(z[9:12])
    pen = 0
    for (tt, aa) in ((t, a), (tp, ap)):
        D2, X2 = comp(tt, aa**2)
        pen += np.sum(np.clip(-D2, 0, None)) + max(-X2, 0) + np.sum(np.clip(aa - 1, 0, None)) + np.sum(np.clip(tt + aa**2 - 3, 0, None)) + max((tt - aa**2).sum() - 3, 0)
    if pen > 0: return 10 + pen
    D2, X2 = comp(t, a**2); D2p, X2p = comp(tp, ap**2)
    return np.sum(1 - a*ap - np.sqrt(t*tp)) + 2*np.sum(np.sqrt(D2*D2p)) - 6*np.sqrt(X2*X2p)
best = 9
for _ in range(250):
    z = np.concatenate([rng.uniform(0, 1.5, 3), rng.uniform(0, 1, 3), rng.uniform(0, 1.5, 3), rng.uniform(0, 1, 3)])
    r = minimize(f, z, method='Nelder-Mead', options=dict(maxiter=3000))
    if r.fun < best: best = r.fun; arg = np.abs(r.x)
print(best); print(np.round(arg, 4))
