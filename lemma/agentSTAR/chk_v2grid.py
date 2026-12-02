"""Robust check that max_e V2(e) < sum_pi C^2 for a saved state: vectorised grid over CP^2 + local refinement."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from slib import *
P = np.load(sys.argv[1]); P = P/np.linalg.norm(P)
M = rhoL(P); n = 36
t1, t2, f1, f2 = np.meshgrid(np.linspace(0, np.pi/2, n), np.linspace(0, np.pi/2, n), np.linspace(0, 2*np.pi, n, endpoint=False), np.linspace(0, 2*np.pi, n, endpoint=False), indexing='ij')
E = np.stack([np.cos(t1), np.sin(t1)*np.cos(t2)*np.exp(1j*f1), np.sin(t1)*np.sin(t2)*np.exp(1j*f2)], -1).reshape(-1, 3)
X = np.einsum('ka,lac->klc', E.conj(), P); M1 = X @ X.conj().transpose(0, 2, 1); M2 = M[None] - M1
def bv(M): return np.real(M[:, 0, 0]+M[:, 1, 1]), np.stack([2*M[:, 0, 1].real, -2*M[:, 0, 1].imag, (M[:, 0, 0]-M[:, 1, 1]).real], 1)
(p1, s1), (p2, s2) = bv(M1), bv(M2)
v = np.sum((p2[:, None]*s1 - p1[:, None]*s2)**2, 1)/(p1*p2*(p1+p2) + 1e-300)
idx = np.argsort(v)[-30:]
best = v.max()
for i in idx:
    o = minimize(lambda x: -V2e(P, x[:3]+1j*x[3:]), np.concatenate([E[i].real, E[i].imag]), method='BFGS', options={'gtol': 1e-13})
    best = max(best, -o.fun)
print(f'grid max {v.max():.8f}  refined max V2 {best:.8f}  sumC2 {lhs(P):.8f}  T {Tval(P):.8f}  diff sumC2-V2 {lhs(P)-best:.3e}')
