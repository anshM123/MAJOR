"""Qubit-open box: for complex a,b in (C^3)^{(x)n}:  q(a^b) + g q(Im(ab^+ - ba^+)) >= 0 ?
g*(n) = inf_{q(ImM)<0} q(N)/(-q(ImM)).  Real parametrisation a=p+iq, b=r+it."""
import numpy as np, sys
from scipy.optimize import minimize
from jlib import apply_w, WB
n = int(sys.argv[1]); dold = 3; rng = np.random.default_rng(n)
m = 3 ** n; sh = (3,) * n
def qf(X, Y=None):
    Y = X if Y is None else Y
    return np.sum(X * apply_w(Y, n, [WB] * n))
def parts(v):
    p, q, r, t = [v[i * m:(i + 1) * m].reshape(sh) for i in range(4)]
    o = np.multiply.outer
    N1 = o(p, r) - o(r, p) - o(q, t) + o(t, q)
    N2 = o(p, t) - o(t, p) + o(q, r) - o(r, q)
    S = o(q, r) + o(r, q) - o(p, t) - o(t, p)
    return N1, N2, S
def f(v, g):
    N1, N2, S = parts(v)
    nn = np.sum(N1 ** 2) + np.sum(N2 ** 2) + np.sum(S ** 2)
    return (qf(N1) + qf(N2) + g * qf(S)) / nn
g = 4.0
for g in [4.0, 4.2]:
    best = np.inf
    for s in range(8):
        r = minimize(lambda v: f(v, g), rng.standard_normal(4 * m), method='L-BFGS-B', options={'maxiter': 3000})
        best = min(best, r.fun)
    print(f'n={n} g={g}: min = {best:+.3e}', flush=True)
