import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tpauli import *
from scipy.optimize import minimize
import lib
U, V = lib.fam('F1'); print('check pin F1', pin(torch.tensor(U,dtype=CT), torch.tensor(V,dtype=CT)).item(), 'g3', g3(torch.tensor(U,dtype=CT), torch.tensor(V,dtype=CT)).item())
def fg(x, fn):
    p = torch.tensor(x, requires_grad=True); U, V = frame_from(p); v = fn(U, V); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
rng = np.random.default_rng(7); best = 9
for s in range(int(sys.argv[1]) if len(sys.argv)>1 else 10):
    r = minimize(fg, rng.standard_normal(64), args=(pin,), jac=True, method='L-BFGS-B', options={'maxiter': 3000})
    U, V = frame_from(torch.tensor(r.x)); print(f'start {s}: PIN {r.fun:.3e}  G3 {g3(U,V).item():.3e}', flush=True)
    if r.fun < best: best = r.fun; np.save('pin_best.npy', r.x)
