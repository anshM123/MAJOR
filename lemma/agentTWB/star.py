"""Test (STAR_k):  sqrt(s_0 s'_0) >= q_0 + k * sum_j q_{j}   for unit phi, chi on m sites (dim d).
  s_0 = <phi phi|Pi_0|phi phi>, s'_0 = <chi chi|Pi_0|chi chi>, q_T = <phi chi|Pi_T|phi chi>  (Pi_0 = all-symmetric)
Maximise viol = q_0 + k q_1 - sqrt(s_0 s'_0).  usage: star.py m d k nrand"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
import sl, twb
torch.set_default_dtype(torch.float64)
def pats(X, Y, m):
    subs = twb.subsets(m)
    T = {R: sl.trprod(X, Y, R, m) for R in subs}
    return {E: 2.0 ** (-m) * sum((-1) ** len(set(R) & set(E)) * T[R] for R in subs) for E in subs}
def viol(p, m, d, k):
    D = d ** m; z = torch.complex(p[:2 * D], p[2 * D:]).reshape(2, D)
    X = (z[0] / torch.linalg.norm(z[0])).reshape((d,) * m); Y = (z[1] / torch.linalg.norm(z[1])).reshape((d,) * m)
    q = pats(X, Y, m); s = pats(X, X, m); s2 = pats(Y, Y, m)
    return q[()] + k * sum(q[(j,)] for j in range(m)) - twb.sqp(s[()] * s2[()])
if __name__ == '__main__':
    m, d, k, nr = int(sys.argv[1]), int(sys.argv[2]), float(eval(sys.argv[3], {"sqrt2": 2**0.5})), int(sys.argv[4])
    rng = np.random.default_rng(0); D = d ** m
    def fg(x):
        p = torch.tensor(x, requires_grad=True); v = viol(p, m, d, k); (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    starts = [rng.standard_normal(4 * D) for _ in range(nr)] + sl.structured(m, d, rng)
    best = -9
    for x0 in starts:
        r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 3000}); best = max(best, -r.fun)
    print(f'STAR m={m} d={d} k={k:.4f}: max violation {best:+.3e}', flush=True)
