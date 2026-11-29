import numpy as np, sys
from qlib import *
p = np.load(sys.argv[1]); n = int(sys.argv[2]); N = n + 1; dims = (3,) * N; m = 3 ** N
x = p[:m].reshape(dims); y = p[m:].reshape(dims)
X = np.stack([x.ravel(), y.ravel()]); U, S, Vt = np.linalg.svd(X, full_matrices=False)
u, w = Vt[0].reshape(dims), Vt[1].reshape(dims)
for s in range(N):
    Mu = np.moveaxis(u, s, 0).reshape(3, -1); Mw = np.moveaxis(w, s, 0).reshape(3, -1)
    R = Mu @ Mu.T + Mw @ Mw.T
    ev, O = np.linalg.eigh(R)
    u = np.moveaxis(np.tensordot(O.T, np.moveaxis(u, s, 0), 1), 0, s)
    w = np.moveaxis(np.tensordot(O.T, np.moveaxis(w, s, 0), 1), 0, s)
# rotate within the (u,w) plane to make u sparse: try angles
best = None
for th in np.linspace(0, np.pi, 3601):
    a = np.cos(th) * u + np.sin(th) * w
    sc = np.sum(np.abs(a) > 1e-3)
    if best is None or sc < best[0]: best = (sc, th)
th = best[1]; a = np.cos(th) * u + np.sin(th) * w; b = -np.sin(th) * u + np.cos(th) * w
for name, v in [('a', a), ('b', b)]:
    idx = np.argwhere(np.abs(v) > 1e-4)
    print(name, [(tuple(i), round(float(v[tuple(i)]), 4)) for i in idx])
