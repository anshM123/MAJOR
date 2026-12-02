import numpy as np, sys
sys.path.insert(0, '.')
from scipy.optimize import minimize
def cs(v, m):
    al, be, ga = np.clip(v, 1e-12, 1-1e-12)
    return np.array([1/(m[0]/be + m[1]/al), 1/(m[0]/ga + m[2]/(1-al)), 1/(m[1]/(1-ga) + m[2]/(1-be))])
rng = np.random.default_rng(1)
M = [rng.dirichlet(np.ones(3)*s) for s in (0.3, 1, 3) for _ in range(3000)] + [np.ones(3)/3, np.array([.5, .5, 0]), np.array([1, 0, 0]), np.array([.4, .4, .2])]
def worst(p, k):
    g = lambda t: t**p + k
    out = 9
    for m in M:
        f = lambda ma, mb, mc: g(mb)/(g(mb)+g(mc))
        v = cs((f(m[0], m[1], m[2]), f(m[1], m[0], m[2]), f(m[2], m[0], m[1])), m).min(); out = min(out, v)
    return out
for p in (0.5, 1, 2):
    for k in (0, 0.05, 0.1, 0.2):
        print(p, k, round(worst(p, k), 5))
