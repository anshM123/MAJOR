"""d=3 per-sector bound: g(P_j) + 1/2 sum_{planes pi of coordinate ONB} C(rho^pi_jL) C(sigma^pi_jL) >= 0 (adversarial)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *
def conc(r):
    r = (r + r.conj().T) / 2
    w, Q = torch.linalg.eigh(r); sq = Q @ torch.diag(torch.sqrt(torch.clamp(w, min=1e-18)).to(r.dtype)) @ Q.conj().T
    R = sq @ J @ r.conj() @ J @ sq
    l = torch.sqrt(torch.clamp(torch.linalg.eigvalsh((R + R.conj().T) / 2), min=1e-24)).flip(0)
    return torch.clamp(l[0] - l[1] - l[2] - l[3], min=0)
torch.set_num_threads(1)
n, starts, seed = map(int, sys.argv[1:4]); d = 3; rng = np.random.default_rng(seed); D = d**n
planes = [(0, 1), (0, 2), (1, 2)]
def comp(X, j, pl):
    psi = torch.movedim(X, 0, -1); A = torch.movedim(psi, (j, n), (0, 1))[list(pl)].reshape(4, -1)
    return A @ A.conj().T
best = 9
for s in range(starts):
    def fg(x):
        p = torch.tensor(x, requires_grad=True); U, V = frame_from(p, n, d); P = Pmats(U, V, n)
        v = gtorch(P[(0,)]) + 0.5 * sum(conc(comp(U, 0, pl)) * conc(comp(V, 0, pl)) for pl in planes)
        v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
    r = minimize(fg, rng.standard_normal(8*D), jac=True, method='L-BFGS-B', options={'maxiter': 2000}); best = min(best, r.fun)
print(f'n={n} d=3: min [g_j + 1/2 sum_pi C C] = {best:.3e}')
