# max over 4-qubit psi (rho_L = I/2) of  sum_j (tau_j + w*|T_j^T a_j|)
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tfos import *
w = float(sys.argv[1]); rng = np.random.default_rng(1); best = -9
for st in range(12):
    p = torch.tensor(rng.standard_normal(64), requires_grad=True)
    opt = torch.optim.LBFGS([p], max_iter=500, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-15)
    def f():
        U, V = frames(p); R = Rall(psi_of(U))
        tau = (R[:, 1:, 1:] ** 2).sum((1, 2)); a = R[:, 1:, 0]
        ta = torch.stack([sq(((R[j, 1:, 1:].T @ a[j]) ** 2).sum()) for j in range(3)])
        return -(tau.sum() + w * ta.sum())
    def cl():
        opt.zero_grad(); v = f(); v.backward(); return v
    opt.step(cl); v = -f().item(); best = max(best, v)
    print(st, round(v, 8), flush=True)
print('w', w, 'max', best)
