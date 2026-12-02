import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from linlib import *
from scipy.optimize import minimize
n = 2; B = basis(n); D = 4
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = F(psi_from(p, n), B, n); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
rng = np.random.default_rng(11)
for st in range(1,5):
    r = minimize(fg, rng.standard_normal(2*D**4), jac=True, method='L-BFGS-B', options={'maxiter':8000, 'ftol':1e-15, 'gtol':1e-12})
    Psi = psi_from(torch.tensor(r.x), n)
    Y = Psi.reshape(4,4,4,4).permute(0,2,1,3).reshape(16,16)
    sv = torch.linalg.svdvals(Y).numpy()
    vals = []
    for S in subsets(n):
        s_ = torch.linalg.svdvals(B[S].T @ Psi @ B[S]).numpy(); vals.append(2**len(S)*(s_.sum()-2*s_[0]))
    print(f'F={r.fun:.2e} sectors', np.round(vals,4), 'Plucker sv', np.round(sv[:6]/sv[0],3), flush=True)
    for S in subsets(n):
        s_ = torch.linalg.svdvals(B[S].T @ Psi @ B[S]).numpy(); print('   ', S, np.round(s_[:6],4))
    if st >= 2: break
