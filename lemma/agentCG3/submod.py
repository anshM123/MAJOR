"""Candidate (Task 2): g(P_{S u j}) - g(P_S) - g(P_j) >= c ?  Adversarial min of the gap (exact g, torch grads).
usage: python3 -I submod.py n d S j starts seed   (S as e.g. 01)"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *
torch.set_num_threads(1)
n, d = int(sys.argv[1]), int(sys.argv[2]); S = tuple(int(c) for c in sys.argv[3]); j = int(sys.argv[4])
starts, seed = int(sys.argv[5]), int(sys.argv[6]); rng = np.random.default_rng(seed)
Sj = tuple(sorted(S + (j,)))
def fg(x):
    p = torch.tensor(x, requires_grad=True); U, V = frame_from(p, n, d); P = Pmats(U, V, n)
    v = gtorch(P[Sj]) - gtorch(P[S]) - gtorch(P[(j,)]); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy().copy())
best = 9
for s in range(starts):
    r = minimize(fg, rng.standard_normal(8 * d**n), jac=True, method='L-BFGS-B', options={'maxiter': 2000})
    U, V = frame_from(torch.tensor(r.x), n, d); P = Pmats(U, V, n)
    ex = gval(P[Sj]) - gval(P[S]) - gval(P[(j,)]); best = min(best, ex)
print(f'n={n} d={d} S={S} j={j}: min [g(S+j) - g(S) - g(j)] = {best:.6f}')
