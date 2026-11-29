"""Bisection for g*(n) of the qubit-open lemma, then independent verification in the J-picture."""
import numpy as np, sys
from scipy.optimize import minimize
sys.argv = [sys.argv[0], sys.argv[1], '3', '1', '1'] + sys.argv[2:]
exec(open('t29_L4fast.py').read().split('best = np.inf')[0])
from qlib import channels, form
def run(gv, st=3):
    global g
    g = gv
    best = (np.inf, None)
    for s in range(st):
        r = minimize(f, rng.standard_normal(4 * m), jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'gtol': 1e-12, 'ftol': 1e-16})
        if r.fun < best[0]: best = (r.fun, r.x)
    return best
lo, hi = 2.0, 3.0; wit = None
for it in range(14):
    mid = (lo + hi) / 2; v, x = run(mid)
    if v < -1e-12: hi = mid; wit = (mid, x)
    else: lo = mid
print(f'n={n}: g* in [{lo:.5f}, {hi:.5f}]')
gm, v = wit
p, q, r, t = [v[i * m:(i + 1) * m].reshape(sh) for i in range(4)]
a = p + 1j * q; b = r + 1j * t
xi, eta = a.conj(), b.conj()
x = np.zeros(sh + (3,)); y = np.zeros(sh + (3,))
x[..., 0] = np.sqrt(2) * xi.real; x[..., 1] = np.sqrt(2) * xi.imag
y[..., 0] = np.sqrt(2) * eta.real; y[..., 1] = np.sqrt(2) * eta.imag
J = np.multiply.outer(x, y) - np.multiply.outer(y, x); J /= np.sqrt(np.sum(J * J))
s, R = channels(J, n + 1)
print('J-picture: s =', s, ' R =', np.round(R, 8))
print('ratio s/(-2 R_22) =', s / (-2 * R[2, 2]), '  check EP: s + 2TrR =', s + 2 * np.trace(R))
np.save(f'gstar_wit_n{n}.npy', v)
