import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from linlib import *
from scipy.optimize import minimize
n = 2; B = basis(n); D = 4
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = F(psi_from(p, n), B, n); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
rng = np.random.default_rng(12)
for st in range(3):
    r = minimize(fg, rng.standard_normal(2*D**4), jac=True, method='L-BFGS-B', options={'maxiter':8000, 'ftol':1e-15, 'gtol':1e-12})
    Psi = psi_from(torch.tensor(r.x), n).numpy()
    top = {}
    for S in subsets(n):
        Bs = B[S].numpy(); M = Bs.T @ Psi @ Bs
        Uu, sv, Vh = np.linalg.svd(M); top[S] = Bs @ Vh[0].conj()   # right singular vector in full space
        # full-space top vector: x with x^T Psi x maximal: use conj of left sv? check
        x = top[S]; print(S, 'check |x^T Psi x|', abs(x @ Psi @ x), 'sigma1', sv[0])
    print(f'F={r.fun:.1e}  overlaps:', {f'{a}-{b}': round(abs(np.vdot(top[a], top[b])),3) for a in top for b in top if a < b})
