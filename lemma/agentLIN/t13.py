"""Adversarial minimisation of F/||T|| on V_n (magic basis), seeds: random | diag-tight + noise."""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from tlin import Mag
from scipy.optimize import minimize
n = int(sys.argv[1]); seed = int(sys.argv[2]); nst = int(sys.argv[3]); mode = sys.argv[4]; maxit = int(sys.argv[5])
rng = np.random.default_rng(seed); M = Mag(n); D = 2**n; m = D**4
def p_from_T(T):
    Psi = M.Mg.conj() @ T @ M.Mg.conj().T
    Y = Psi.reshape(D,D,D,D).permute(0,2,1,3).reshape(-1)
    return np.concatenate([Y.real.numpy(), Y.imag.numpy()])
def fg(x):
    p = torch.tensor(x, requires_grad=True); T = M.T_from_p(p)
    v = M.F(T)/torch.linalg.matrix_norm(T, ord=2); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
diag = np.load(f'diag_tight_n{n}.npy') if mode == 'diag' else None
best = 9
for st in range(nst):
    t0 = time.time()
    if mode == 'diag':
        T0 = torch.tensor(np.diag(diag[st % len(diag)]).astype(complex)); x0 = p_from_T(T0)
        x0 = x0/np.linalg.norm(x0) + 0.3*rng.standard_normal(2*m)/np.sqrt(2*m)
    else:
        x0 = rng.standard_normal(2*m)
    r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter':maxit})
    best = min(best, r.fun)
    print(f'n={n} {mode} start {st}: F/||T|| = {r.fun:.4e}  ({time.time()-t0:.0f}s, {r.nit} it)', flush=True)
    if r.fun < best + 1e-12: np.save(f'adv_best_n{n}_{mode}.npy', r.x.astype(np.float32))
print('best', best)
