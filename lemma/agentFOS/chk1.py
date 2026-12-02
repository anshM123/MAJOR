import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
from fos import *
rng = np.random.default_rng(2)
eta = np.array([1., -1, -1, -1])
def lorentz(p):
    p = np.asarray(p)
    # generator: boosts p[0:3], rotations p[3:6]
    K = np.zeros((4, 4)); K[0, 1:] = p[:3]; K[1:, 0] = p[:3]
    w = p[3:]; K[1:, 1:] = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    return expm(K)
def val(L, R, S): return np.sum(eta[:, None] * (R @ L.T) * S)
for trial in range(3):
    U = rand_frame(rng); V = rand_frame(rng); psi = psi_from(U); phi = psi_from(V)
    g = gvals(U, V)
    for j in range(3):
        R = Rmat(psi, j); S = Rmat(phi, j)
        best = 9
        for s in range(3):
            r = minimize(lambda p: val(lorentz(p), R, S), rng.standard_normal(6) * 0.5, method='BFGS')
            best = min(best, r.fun)
        print(trial, j, round(g[j], 6), round(best, 6))
