# minimise q_{n,1}(C)/||C||^2 = E[(-2)^K] over rank-2 C (no slice constraint)
import sys, numpy as np
from scipy.optimize import minimize
from sclib import sectors, unpack
n, d, starts = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
def f(z):
    X, Y = unpack(z, n, d, 2); C = X @ Y.conj().T
    comps = sectors(C, n, d, n)
    G = sum(((-2.0) ** k) * c for k, c in enumerate(comps))
    N = np.vdot(C, C).real; F = np.vdot(C, G).real; v = F / N
    W = (G - v * C) / N; gX = W @ Y; gY = W.conj().T @ X
    g = np.concatenate([2*gX.real.ravel(), 2*gX.imag.ravel(), 2*gY.real.ravel(), 2*gY.imag.ravel()])
    return v, g
rng = np.random.default_rng(1); best = 9
for s in range(starts):
    r = minimize(f, rng.standard_normal(4*d**n*2), jac=True, method='L-BFGS-B', options={'maxiter':3000})
    best = min(best, r.fun)
print(f"n={n} d={d}: min E[(-2)^K] = {best:.6f}")
