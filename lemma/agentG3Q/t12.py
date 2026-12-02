import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from linlib import *
from scipy.optimize import minimize
n = int(sys.argv[1]); B = basis(n); D = 2**n
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = F(psi_from(p, n), B, n); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
rng = np.random.default_rng(int(sys.argv[2]))
for st in range(int(sys.argv[3])):
    r = minimize(fg, rng.standard_normal(2*D**4), jac=True, method='L-BFGS-B', options={'maxiter':int(os.environ.get('MAXIT','5000'))})
    print(f'n={n} start {st}: min F = {r.fun:.4e}', flush=True)
