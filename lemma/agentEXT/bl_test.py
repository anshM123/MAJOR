"""Boundary lemma (BL) test: the singular set of r = -Q/sqrt(SS') is {u0 or u1 product}.
(a) near (pi, w) with pi product and w in V1(pi) (single excitations), w entangled: limsup r <= 0 (PROVED in PROOF.md §3);
(b) near one-site frames (pi, pi1), pi1 = |b>_j pi_rest: limsup r = sup of a ratio of quadratic forms (computed here).
For each we maximise r over frames at distance eps from the boundary point, eps -> 0."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
from scipy.optimize import minimize
rng = np.random.default_rng(5)
def r_of(u0, u1, n, d):
    U = torch.stack([u0, u1]); Q_, _ = torch.linalg.qr(U.T); U = Q_.T
    S, S2, Q = SSQ_fast(U, n, d, om_c1(n)); return -Q / torch.sqrt(S * S2 + 1e-300)
def worst_near(p0, p1, n, d, eps, nst=6):
    D = d ** n; best = -1e9
    for s in range(nst):
        z0 = rng.standard_normal(4 * D)
        def f(z):
            zt = torch.tensor(z, requires_grad=True)
            a = torch.complex(zt[:D], zt[D:2 * D]); b = torch.complex(zt[2 * D:3 * D], zt[3 * D:])
            a = a / a.norm(); b = b / b.norm()
            v = -r_of(p0 + eps * a, p1 + eps * b, n, d); g, = torch.autograd.grad(v, zt)
            return v.item(), g.numpy().copy()
        res = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 3000})
        best = max(best, -res.fun)
    return best
for n, d in [(3, 2), (4, 2), (3, 3)]:
    D = d ** n
    pi = torch.tensor(ket([0] * n, d))
    w = sum(torch.tensor(ket([1 if k == j else 0 for k in range(n)], d)) * (j + 1) for j in range(n)); w = w / w.norm()
    one = torch.tensor(ket([1] + [0] * (n - 1), d))
    for eps in [1e-1, 1e-2, 1e-3]:
        print(f'n={n} d={d} eps={eps:.0e}:  sup r near (pi, W-type) = {worst_near(pi, w, n, d, eps):+.5f}   '
              f'sup r near one-site frame = {worst_near(pi, one, n, d, eps):+.5f}', flush=True)
