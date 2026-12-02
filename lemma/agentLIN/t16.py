"""Adversarial search with smoothed top singular value (soft-max, beta ramp) on V_n, magic basis; report exact F/||T||."""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from tlin import Mag
from scipy.optimize import minimize
n = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2])); nst = int(sys.argv[3]); maxit = int(sys.argv[4])
M = Mag(n); D = 2**n; m = D**4
def Fsm(T, beta):
    tot = 0
    for S, I in M.idx.items():
        sv = torch.linalg.svdvals(T[I][:, I]); tot = tot + 2**len(S)*(sv.sum() - 2*torch.logsumexp(beta*sv, 0)/beta)
    return tot
def mk(beta):
    def fg(x):
        p = torch.tensor(x, requires_grad=True); T = M.T_from_p(p); T = T/torch.linalg.norm(T)
        v = Fsm(T, beta); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy())
    return fg
gbest = 9
for st in range(nst):
    x = rng.standard_normal(2*m); t0 = time.time()
    for beta in [30, 100, 300, 1000, 3000, 10000]:
        r = minimize(mk(beta), x, jac=True, method='L-BFGS-B', options={'maxiter':maxit}); x = r.x
    def fe(x):
        p = torch.tensor(x, requires_grad=True); T = M.T_from_p(p); v = M.F(T)/torch.linalg.matrix_norm(T, ord=2); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy())
    for k in range(10):
        r = minimize(fe, x, jac=True, method='L-BFGS-B', options={'maxiter':maxit}); x = r.x
    T = M.T_from_p(torch.tensor(x)); val = (M.F(T)/torch.linalg.matrix_norm(T, ord=2)).item()
    _, det = M.F(T/torch.linalg.matrix_norm(T, ord=2), True)
    gbest = min(gbest, val)
    print(f'n={n} start {st}: exact F/||T|| = {val:.3e}  sectors {[round(v.item(),3) for v in det.values()]} ({time.time()-t0:.0f}s)', flush=True)
    if val <= gbest: np.save(f'adv16_best_n{n}.npy', x.astype(np.float32))
print('overall best', gbest)
