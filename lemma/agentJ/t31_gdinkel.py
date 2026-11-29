"""Dinkelbach downward for g*(n) (qubit-open lambda_+), seeded; certificates are explicit (a,b)."""
import numpy as np, sys
from scipy.optimize import minimize
nn_ = sys.argv[1]; dold_ = sys.argv[2]; g0 = float(sys.argv[3]); seed = sys.argv[4] if len(sys.argv) > 4 else None
sys.argv = [sys.argv[0], nn_, dold_, str(g0), '1']
exec(open('t29_L4fast.py').read().split('best = np.inf')[0])
def parts_val(v):
    p, q, r, t = [v[i * m:(i + 1) * m].reshape(sh) for i in range(4)]
    N1 = o(p, r) - o(r, p) - o(q, t) + o(t, q); N2 = o(p, t) - o(t, p) + o(q, r) - o(r, q)
    S = o(q, r) + o(r, q) - o(p, t) - o(t, p)
    return np.sum(N1 * B(N1)) + np.sum(N2 * B(N2)), np.sum(S * B(S))
cur = np.load(seed) if seed else None
for it in range(15):
    best = (np.inf, None)
    for s in range(1 if (cur is not None and it > 0) else 3):
        x0 = cur if (cur is not None and s == 0) else rng.standard_normal(4 * m)
        r = minimize(f, x0, jac=True, method='L-BFGS-B', options={'maxiter': 6000, 'gtol': 1e-13, 'ftol': 1e-16})
        if r.fun < best[0]: best = (r.fun, r.x)
    qN, qS = parts_val(best[1])
    if best[0] < -1e-13 and qS < 0:
        g = qN / (-qS); cur = best[1]; print(f'it {it}: g* <= {g:.6f}', flush=True)
    else:
        print('stop', best[0]); break
np.save(f'gdk_n{n}_d{dold}.npy', cur)
