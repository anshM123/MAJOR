"""T6: look for discrete symmetries g = (U1 (x) U2 (x) U3) pi of an admissible plane S (m = 3):
minimise ||g P g^* - P||^2 over local unitaries (exponential parametrisation) for each copy permutation pi,
from random starts; report distinct solutions (distance of g from the identity on S)."""
import numpy as np, itertools, sys
from scipy.optimize import minimize
from scipy.linalg import expm
from d2lib import *

B = np.load(sys.argv[1]); m = 3; dims = (3,) * m; D = 27
P = B @ B.conj().T
rng = np.random.default_rng(7)

def herm(x):
    H = np.zeros((3, 3), complex)
    iu = np.triu_indices(3, 1)
    H[np.diag_indices(3)] = x[:3]
    H[iu] = x[3:6] + 1j * x[6:9]
    H = H + np.triu(H, 1).conj().T
    return H

def perm_matrix(pi):
    M = np.zeros((D, D))
    for idx in itertools.product(range(3), repeat=m):
        src = np.ravel_multi_index(idx, dims)
        dst = np.ravel_multi_index(tuple(idx[pi.index(i)] for i in range(m)), dims)
        M[dst, src] = 1
    return M

def g_of(x, Pm):
    Us = [expm(1j * herm(x[9 * s:9 * s + 9])) for s in range(m)]
    return kron_all_mat(Us) @ Pm

def kron_all_mat(Ms):
    out = np.array([[1.0 + 0j]])
    for M in Ms:
        out = np.kron(out, M)
    return out

for pi in [p for p in itertools.permutations(range(m)) if p != (0, 1, 2)]:
    Pm = perm_matrix(list(pi))
    sols = []
    for st in range(12):
        x0 = rng.standard_normal(9 * m) * 2
        f = lambda x: np.linalg.norm(g_of(x, Pm) @ P @ g_of(x, Pm).conj().T - P) ** 2
        res = minimize(f, x0, method='BFGS', options={'maxiter': 2000})
        if res.fun < 1e-10:
            g = g_of(res.x, Pm)
            gS = B.conj().T @ g @ B          # action on S (2x2 unitary)
            ev = np.linalg.eigvals(gS)
            sols.append(np.round(np.angle(ev) / (2 * np.pi), 4))
    print('pi =', pi, ': %d / 25 starts (of 12) found a symmetry; eigenphases/(2pi) on S of some:' % len(sols), sols[:6], flush=True)
