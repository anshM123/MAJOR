"""Test single-state bounds on the average purity s_0(chi) = 2^-m sum_R Tr rho_R^2.
  A   = sum_j (1 - lambda_max(rho_j))
  (R2) s_0 >= 2^{-A}            -> report min of  log2(s_0) + A   (must be >= 0)
  (R)  1 - sqrt(s_0) <= (1-1/sqrt2) A -> report max of (1-sqrt s0)/A
usage: r2.py m d nstarts seed which(R2|R)
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
import slt

def stats(p, m, d):
    D = d ** m
    z = torch.complex(p[:D], p[D:]); z = z / torch.linalg.norm(z); X = z.reshape((d,) * m)
    a = []
    for R in range(1 << m):
        pm, r = slt.perm_for(R, m)
        M = X.permute(*pm).reshape(d ** r, -1); G = M.conj().T @ M
        a.append((G.abs() ** 2).sum())
    s0 = torch.stack(a).mean()
    A = 0
    for j in range(m):
        M = X.movedim(j, 0).reshape(d, -1); rho = M @ M.conj().T
        A = A + 1 - torch.linalg.eigvalsh(rho)[-1]
    return s0, A

def obj(p, m, d, which):
    s0, A = stats(p, m, d)
    if which == 'R2':
        return torch.log2(s0) + A          # minimise
    if which == 'R2r':
        return torch.log2(s0) / (A + 1e-12)   # minimise -> max of -log2(s0)/A (must be <= 1)
    return -(1 - torch.sqrt(s0)) / (A + 1e-12)   # minimise -> max ratio

if __name__ == '__main__':
    m, d, ns, seed, which = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    rng = np.random.default_rng(seed); D = d ** m
    def fg(x):
        p = torch.tensor(x, requires_grad=True); v = obj(p, m, d, which); v.backward()
        return v.item(), np.nan_to_num(p.grad.numpy().copy())
    starts = [rng.standard_normal(2 * D) for _ in range(ns)]
    for _ in range(ns):  # near-product starts
        x = np.zeros(2 * D); x[0] = 1; starts.append(x + rng.uniform(0.05, 0.6) * rng.standard_normal(2 * D))
    if d == 2:
        w = slt.wst(m); starts.append(np.concatenate([w.real, w.imag]) + 0.02 * rng.standard_normal(2 * D))
    best = (1e9, None)
    for x0 in starts:
        r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 3000})
        if r.fun < best[0]: best = (r.fun, r.x)
    s0, A = stats(torch.tensor(best[1]), m, d)
    np.save(f'r2best_{which}_m{m}_d{d}.npy', best[1].astype(np.float32))
    if which == 'R2r':
        print(f'R2r m={m} d={d}: max -log2(s0)/A = {-best[0]:.6f} (<=1?)  at s0={s0.item():.5f} A={A.item():.5f}', flush=True)
    elif which == 'R2':
        print(f'R2 m={m} d={d}: min log2(s0)+A = {best[0]:+.6f}  at s0={s0.item():.5f} A={A.item():.5f}', flush=True)
    else:
        print(f'R  m={m} d={d}: max (1-sqrt s0)/A = {-best[0]:.6f}  (1-1/sqrt2={1-2**-.5:.6f}) at s0={s0.item():.5f} A={A.item():.5f}', flush=True)
