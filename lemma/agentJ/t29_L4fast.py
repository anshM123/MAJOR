"""Qubit-open box lemma L_g: q(a^b) + g q(Im(ab^+ - ba^+)) >= 0, a=p+iq, b=r+it, analytic gradient.
old local dim dold (3 = qutrit, 2 = qubit)."""
import numpy as np, sys
from scipy.optimize import minimize
from qlib import apply_old
n = int(sys.argv[1]); dold = int(sys.argv[2]); g = float(sys.argv[3]); starts = int(sys.argv[4])
rng = np.random.default_rng(n * 7 + dold)
sh = (dold,) * n; m = dold ** n
def B(X):
    for s in range(n): X = apply_old(X, n, s)
    return X
o = np.multiply.outer
def f(v):
    p, q, r, t = [v[i * m:(i + 1) * m].reshape(sh) for i in range(4)]
    N1 = o(p, r) - o(r, p) - o(q, t) + o(t, q)
    N2 = o(p, t) - o(t, p) + o(q, r) - o(r, q)
    S = o(q, r) + o(r, q) - o(p, t) - o(t, p)
    nn = np.sum(N1 ** 2) + np.sum(N2 ** 2) + np.sum(S ** 2)
    G1, G2, GS = B(N1), B(N2), B(S)
    val = np.sum(N1 * G1) + np.sum(N2 * G2) + g * np.sum(S * GS)
    rr = val / nn
    H1 = 2 * (G1 - rr * N1).reshape(m, m) / nn; H2 = 2 * (G2 - rr * N2).reshape(m, m) / nn
    HS = 2 * (g * GS - rr * S).reshape(m, m) / nn
    A1 = H1 - H1.T; A2 = H2 - H2.T; SS = HS + HS.T
    P, Qv, Rv, T = p.ravel(), q.ravel(), r.ravel(), t.ravel()
    # N1 = p^r - q^t ; N2 = p^t + q^r ; S = q.r - p.t  (x^y -> grad_x = A y, grad_y = -A x ; x.y -> grad_x = SS y)
    gp = A1 @ Rv + A2 @ T - SS @ T
    gq = -A1 @ T + A2 @ Rv + SS @ Rv
    gr = -A1 @ P - A2 @ Qv + SS @ Qv
    gt = A1 @ Qv - A2 @ P - SS @ P
    return rr, np.concatenate([gp, gq, gr, gt])
best = np.inf
for s in range(starts):
    r = minimize(f, rng.standard_normal(4 * m), jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'gtol': 1e-12, 'ftol': 1e-16})
    best = min(best, r.fun)
print(f'n={n} dold={dold} g={g}: min = {best:+.4e}', flush=True)
