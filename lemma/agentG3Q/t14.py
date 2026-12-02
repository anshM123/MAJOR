import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from linlib import *
from scipy.optimize import minimize
n = 3; B = basis(n); D = 8
tests = {
 'pair(e,123)': {S: (1.0 if S in [(), (0,1,2)] else 0.0) for S in subsets(3)},
 'anc3 (S in {0,1})': {S: (1.0 if 2 not in S else 0.0) for S in subsets(3)},
 'G1lin': {S: (1.0 if len(S) <= 1 else 0.0) for S in subsets(3)},
}
which = sys.argv[1]
w = tests[which]
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = F(psi_from(p, n), B, n, w); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
rng = np.random.default_rng(5)
for st in range(3):
    r = minimize(fg, rng.standard_normal(2*D**4), jac=True, method='L-BFGS-B', options={'maxiter':3000})
    print(which, f'start {st}: min = {r.fun:.4e}', flush=True)
