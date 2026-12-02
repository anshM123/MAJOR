import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch, star, sl
from scipy.optimize import minimize
m, d, k = int(sys.argv[1]), int(sys.argv[2]), float(eval(sys.argv[3])); D = d ** m
rng = np.random.default_rng(0)
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = star.viol(p, m, d, k); (-v).backward()
    return -v.item(), np.nan_to_num(p.grad.numpy().copy())
best = (-9, None)
for x0 in [rng.standard_normal(4 * D) for _ in range(4)] + sl.structured(m, d, rng):
    r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 3000})
    if -r.fun > best[0]: best = (-r.fun, r.x)
x = best[1]; z = (x[:2 * D] + 1j * x[2 * D:]).reshape(2, D); X = z[0] / np.linalg.norm(z[0]); Y = z[1] / np.linalg.norm(z[1])
np.set_printoptions(precision=3, suppress=True)
print('viol', best[0]); print('|phi|^2', np.abs(X) ** 2); print('|chi|^2', np.abs(Y) ** 2, ' overlap', abs(np.vdot(X, Y)))
Xt = torch.tensor(X.reshape((d,) * m)); Yt = torch.tensor(Y.reshape((d,) * m))
for nm, A, B in [('q', Xt, Yt), ('s', Xt, Xt), ("s'", Yt, Yt)]:
    print(nm, {T: round(v.item(), 4) for T, v in star.pats(A, B, m).items() if abs(v.item()) > 1e-4})
