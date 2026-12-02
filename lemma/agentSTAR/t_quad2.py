"""Compare sup over orthonormal bases of sum_c h(e_c) with min Tr H (= sup over rank-1 POVMs)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, glob
from scipy.optimize import minimize
from scipy.linalg import expm
from slib import *
import t_quad as tq
rng = np.random.default_rng(8)
def basis_max(s, starts=8):
    def f(x):
        A = np.zeros((3, 3), complex); iu = np.triu_indices(3, 1)
        A[iu] = x[:3] + 1j*x[3:6]; A = A - A.conj().T + 1j*np.diag(x[6:9]); U = expm(A)
        return -sum(tq.h(s, U[:, c]) for c in range(3))
    return -min(minimize(f, rng.standard_normal(9), method='Nelder-Mead', options={'maxiter': 4000, 'fatol': 1e-12, 'xatol': 1e-9}).fun for _ in range(starts))
if __name__ == '__main__':
    for t in range(12):
        r = rng.integers(2, 7); P = rand_psi(r, rng)
        if t >= 6:  # near-pure
            P[:, :, 1:] *= 0.15; P /= np.linalg.norm(P)
        s = sigma(P); bm = basis_max(s); mt, H = tq.minTrH(s, N=1500, rounds=3)
        print(f'r={r} sumC2(coord) {lhs(P):.6f}  max_bases {bm:.6f}  minTrH(POVM sup) {mt:.6f}', flush=True)
