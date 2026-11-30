"""Local test of the s = 2/5 minimiser: start at the span{|0^n>,W_n} optimum (exact 2x2 eigenvector) plus a random
qutrit perturbation of relative size eps in all of (Y, Z), run L-BFGS, compare with lambda_min(M_n)(1-s)^(n-2).
usage: python local_test.py n eps nstarts maxiter"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import minimize
from multiprocessing import Pool
from sym_core import basis, q_grad
n = int(sys.argv[1]); eps = float(sys.argv[2]); NS = int(sys.argv[3]); MAXIT = int(sys.argv[4]); s = 0.4
B = basis(n); D = len(B); pos = {t: i for i, t in enumerate(B)}
M = np.array([[(1 - s) ** 2, -s * (1 - s)], [-s * (1 - s), ((1 - s) ** 2 + (n - 1) * (1 + s * s)) / n]])
ev, V = np.linalg.eigh(M); target = ev[0] * (1 - s) ** (n - 2)
def f(x):
    Y = (x[:2 * D] + 1j * x[2 * D:4 * D]).reshape(D, 2); Z = (x[4 * D:6 * D] + 1j * x[6 * D:]).reshape(D, 2)
    C = Y @ Z.conj().T; nn = np.vdot(C, C).real
    q, G = q_grad(C, n, s); val = q / nn; Gc = (G - val * C) / nn
    GY = Gc @ Z; GZ = Gc.conj().T @ Y
    return val, 2 * np.concatenate([GY.real.ravel(), GY.imag.ravel(), GZ.real.ravel(), GZ.imag.ravel()])
def run(i):
    rng = np.random.default_rng([n, i])
    Y = np.zeros((D, 2), complex); Z = np.zeros((D, 2), complex)
    a, b = V[:, 0]
    Y[pos[(n, 0, 0)], 0] = a; Z[pos[(n, 0, 0)], 0] = 1; Y[pos[(n - 1, 1, 0)], 1] = b; Z[pos[(n - 1, 1, 0)], 1] = 1
    Y += eps * (rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2))) / np.sqrt(D)
    Z += eps * (rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2))) / np.sqrt(D)
    x0 = np.concatenate([Y.real.ravel(), Y.imag.ravel(), Z.real.ravel(), Z.imag.ravel()])
    v0 = f(x0)[0]
    r = minimize(f, x0, jac=True, method='L-BFGS-B', options={'maxiter': MAXIT, 'gtol': 1e-14, 'ftol': 1e-16})
    return v0, r.fun, r.nit
if __name__ == '__main__':
    with Pool(4) as p:
        res = p.map(run, range(NS))
    for i, (v0, v, it) in enumerate(res):
        print(f"n={n} eps={eps} start {i}: perturbed {v0:.6e} -> {v:.8e} ({it} its);  target {target:.8e};  ratio {v/target:.8f}", flush=True)
