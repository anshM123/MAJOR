"""Long-double L-BFGS polishing at n = 40 (float64 search stalls at ~1e-7 because of its 1e-9 noise).
starts: the float64 best point, a perturbation of it, and two qubit+leakage starts.  usage: python polish_ld.py n s file maxiter"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from fractions import Fraction
from scipy.optimize import minimize
from multiprocessing import Pool
from sym_core import basis, q_grad_ld
n = int(sys.argv[1]); S = Fraction(sys.argv[2]); fn = sys.argv[3]; MAXIT = int(sys.argv[4])
B = basis(n); D = len(B)
def f(x):
    Y = (x[:2 * D] + 1j * x[2 * D:4 * D]).reshape(D, 2); Z = (x[4 * D:6 * D] + 1j * x[6 * D:]).reshape(D, 2)
    C = Y @ Z.conj().T; nn = np.vdot(C, C).real
    q, G = q_grad_ld(C, n, S); q = float(q); G = G.astype(complex)
    val = q / nn; Gc = (G - val * C) / nn; GY = Gc @ Z; GZ = Gc.conj().T @ Y
    return val, 2 * np.concatenate([GY.real.ravel(), GY.imag.ravel(), GZ.real.ravel(), GZ.imag.ravel()])
pack = lambda Y, Z: np.concatenate([Y.real.ravel(), Y.imag.ravel(), Z.real.ravel(), Z.imag.ravel()])
def run(i):
    rng = np.random.default_rng([n, 7, i])
    C = np.load(fn); U, sv, Vh = np.linalg.svd(C)
    Y = U[:, :2] * np.sqrt(sv[:2]); Z = Vh[:2].conj().T * np.sqrt(sv[:2])
    if i == 1:
        Y = Y + 1e-2 * (rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2))) / np.sqrt(D)
    if i >= 2:
        qb = [k for k, t in enumerate(B) if t[2] == 0]
        Y = np.zeros((D, 2), complex); Z = np.zeros((D, 2), complex)
        Y[qb] = rng.standard_normal((len(qb), 2)) + 1j * rng.standard_normal((len(qb), 2))
        Z[qb] = rng.standard_normal((len(qb), 2)) + 1j * rng.standard_normal((len(qb), 2))
        Y += 1e-2 * (rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2)))
        Z += 1e-2 * (rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2)))
    x0 = pack(Y, Z); v0 = f(x0)[0]
    r = minimize(f, x0, jac=True, method='L-BFGS-B', options={'maxiter': MAXIT, 'gtol': 1e-16, 'ftol': 1e-18})
    Yb = (r.x[:2 * D] + 1j * r.x[2 * D:4 * D]).reshape(D, 2); Zb = (r.x[4 * D:6 * D] + 1j * r.x[6 * D:]).reshape(D, 2)
    Cb = Yb @ Zb.conj().T; np.save(f"bestLDpolish{i}_n{n}_s{sys.argv[2].replace('/', 'o')}_d3.npy", Cb / np.linalg.norm(Cb))
    return v0, r.fun, r.nit
if __name__ == '__main__':
    with Pool(4) as p:
        res = p.map(run, range(4))
    for i, (v0, v, it) in enumerate(res):
        print(f"LD polish n={n} s={S} start {i}: {v0:+.6e} -> {v:+.6e} ({it} its)", flush=True)
