"""n=3 adversarial with warm restarts (nonsmooth F): random starts, report F/||T||."""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from tlin import Mag
from scipy.optimize import minimize
n = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2])); nst = int(sys.argv[3]); rounds = int(sys.argv[4])
M = Mag(n); D = 2**n; m = D**4
def fg(x):
    p = torch.tensor(x, requires_grad=True); T = M.T_from_p(p)
    v = M.F(T)/torch.linalg.matrix_norm(T, ord=2); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy())
gbest = 9
for st in range(nst):
    x = rng.standard_normal(2*m); best = 9; t0 = time.time()
    for rd in range(rounds):
        r = minimize(fg, x, jac=True, method='L-BFGS-B', options={'maxiter':2000})
        if r.fun < best: best = r.fun; x = r.x
        x = x + 1e-3*np.linalg.norm(x)/np.sqrt(len(x))*rng.standard_normal(len(x))
    gbest = min(gbest, best)
    print(f'n={n} start {st}: F/||T|| = {best:.3e} ({time.time()-t0:.0f}s)', flush=True)
    if best <= gbest: np.save(f'adv15_best_n{n}.npy', x.astype(np.float32))
print('overall best', gbest)
