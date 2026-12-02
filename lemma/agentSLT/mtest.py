"""Test (M): e(phi,chi) >= theta [e(phi,phi) + e(chi,chi)] -> report min ratio e(phi,chi)/(e(phi,phi)+e(chi,chi)).
Also the weaker needed form: (1-t)e/t >= theta' [ (1-s) + (1-s') ]  -> report min of (1-t)e/t / (2 - s - s').
usage: mtest.py m d t nstarts seed mode(M|N)"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
import slt
m, d, t, ns, seed, mode = int(sys.argv[1]), int(sys.argv[2]), float(eval(sys.argv[3])), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
D = d ** m
def f(p):
    z = torch.complex(p[:2 * D], p[2 * D:]).reshape(2, D)
    X = (z[0] / torch.linalg.norm(z[0])).reshape((d,) * m); Y = (z[1] / torch.linalg.norm(z[1])).reshape((d,) * m)
    Q = slt.quantities(X, Y, m, d, t)
    if mode == 'M':
        e1 = slt.quantities(X, X, m, d, t)['e']; e2 = slt.quantities(Y, Y, m, d, t)['e']
        return Q['e'] / (e1 + e2 + 1e-12)
    return (1 - t) / t * Q['e'] / (2 - Q['s'][0] - Q['s2'][0] + 1e-12)
rng = np.random.default_rng(seed)
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = f(p); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
best = (9e9, None)
starts = [rng.standard_normal(4 * D) for _ in range(ns)]
if d == 2:
    for _ in range(2):
        z = np.stack([slt.zeros(m), slt.wst(m)]) + 0.05 * (rng.standard_normal((2, D)) + 1j * rng.standard_normal((2, D)))
        starts.append(np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)]))
for x0 in starts:
    r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 3000})
    if r.fun < best[0]: best = (r.fun, r.x)
print(f'{mode} m={m} d={d} t={t:.4f}: min ratio {best[0]:.6f}', flush=True)
np.save(f'mbest_{mode}_m{m}_d{d}.npy', best[1].astype(np.float32))
