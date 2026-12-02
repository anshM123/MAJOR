import numpy as np
def cs(v, m):
    al, be, ga = v
    return np.array([1/(m[0]/be + m[1]/al), 1/(m[0]/ga + m[2]/(1-al)), 1/(m[1]/(1-ga) + m[2]/(1-be))])
rng = np.random.default_rng(1)
M = [rng.dirichlet(np.ones(3)*s) for s in (0.2, 1, 5) for _ in range(20000)] + [np.ones(3)/3]
for p in (0.25, 0.5, 0.75, 1.0):
  for q in (0.5, 1.0):
    def f(ma, mb, mc):   # x_{(ab),a}
        u = (mb + q*ma)**p; w = (mc + q*ma)**p; return u/(u+w)
    w = min(cs((f(m[0], m[1], m[2]), f(m[1], m[0], m[2]), f(m[2], m[0], m[1])), m).min() for m in M)
    print(p, q, round(w, 5))
