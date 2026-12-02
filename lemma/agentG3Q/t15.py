"""Local test of G3-Lin at tight product points: F(Psi0 + t*delta) for delta in V (general), small t."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from linlib import *
import lib
from scipy.optimize import minimize
n=3; B = basis(n)
def projV(Y):   # Y general 8x8x8x8 [h1,h2,h1',h2'] -> antisym both
    Y = Y - Y.permute(1,0,2,3); Y = Y - Y.permute(0,1,3,2)
    return Y.permute(0,2,1,3).reshape(64,64)
rng = np.random.default_rng(0)
for nm in lib.FAMS:
    U, V = lib.fam(nm); U, V = lib.lu(U, V, rng)
    P0 = product_psi(U, V); P0 = P0/torch.linalg.matrix_norm(P0, ord=2)
    F0 = F(P0, B, n).item()
    for t in [1e-2, 1e-3]:
        def fg(x):
            p = torch.tensor(x, requires_grad=True)
            d = projV(torch.complex(p[:4096], p[4096:]).reshape(8,8,8,8)); d = d/torch.linalg.norm(d)
            v = (F(P0 + t*d, B, n) - F0)/t; v.backward()
            return v.item(), np.nan_to_num(p.grad.numpy())
        best = 9
        for st in range(3):
            r = minimize(fg, rng.standard_normal(8192), jac=True, method='L-BFGS-B', options={'maxiter':1500})
            best = min(best, r.fun)
        print(f'{nm:8s} F0={F0:.1e} t={t}: min [F(P0+t d)-F0]/t = {best:.4e}', flush=True)
