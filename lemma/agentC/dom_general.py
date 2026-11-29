"""Top-singular-pair dominance for general rank-two C:
     C = u w^* + s u2 w2^*  (u ⊥ u2, w ⊥ w2, 0 <= s <= 1), Delta = Re <u| Phi_t(C) |w>.
At a critical zero Phi_t(C) w = 0, so Delta = 0; if Delta > 0 for all C at some t, there is no
critical zero there.  Reports min Delta and thickness of the minimiser.
usage: python3 dom_general.py n t runs seed [herm]
"""
import sys
import numpy as np
from scipy.optimize import minimize
from clib import Phi, thickness

n = int(sys.argv[1]); t = float(sys.argv[2]); runs = int(sys.argv[3]); seed = int(sys.argv[4])
herm = len(sys.argv) > 5
N = 3 ** n
rng = np.random.default_rng(seed)


def build(x):
    c = lambda k: x[2 * k * N:(2 * k + 1) * N] + 1j * x[(2 * k + 1) * N:(2 * k + 2) * N]
    u, w, u2, w2 = c(0), c(1), c(2), c(3)
    u = u / np.linalg.norm(u)
    u2 = u2 - u * np.vdot(u, u2); u2 /= np.linalg.norm(u2)
    if herm:
        w, w2 = u, u2
        s = np.tanh(x[-1])
    else:
        w = w / np.linalg.norm(w)
        w2 = w2 - w * np.vdot(w, w2); w2 /= np.linalg.norm(w2)
        s = 1 / (1 + np.exp(-x[-1]))
    C = np.outer(u, w.conj()) + s * np.outer(u2, w2.conj())
    return C, u, w


def delta(x):
    C, u, w = build(x)
    return np.real(np.vdot(u, Phi(C, n, t) @ w))


best = 1e9; bx = None
for r in range(runs):
    res = minimize(delta, rng.standard_normal(8 * N + 1), method='L-BFGS-B', options={'maxiter': 6000})
    if res.fun < best:
        best = res.fun; bx = res.x
    print(f"run {r}: min Delta = {res.fun:.6e}", flush=True)
C, u, w = build(bx)
th, eu, ev = thickness(C, n)
print("best", best, " sharp (1-2t)(1-t)^(n-1) =", (1 - 2 * t) * (1 - t) ** (n - 1), " thickness of minimiser", th)
print(" range marginal spectra:", [np.round(e, 3) for e in eu])
np.save(f"dom_min_n{n}_t{t}_{'h' if herm else 'g'}.npy", bx)
