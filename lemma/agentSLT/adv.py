"""Adversarial search for the SL ratio  rho = (1 - Bx) / (e/t)   (SL_t  <=>  rho <= 1 - t).
mode 'B'  : Bx = B_spec (true SL)
mode 'S0' : Bx = sqrt(s_0 s'_0)  (simplified target ST, stronger than SL)
mode 'P'  : phi fixed = |0^m>  (product spectator), Bx = B_spec = sqrt(s'_0)
usage: adv.py m d t mode nstarts seed
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
import slt

def ratio_t(p, m, d, t, mode):
    D = d ** m
    z = torch.complex(p[:2 * D], p[2 * D:]).reshape(2, D)
    X = z[0] / torch.linalg.norm(z[0]); Y = z[1] / torch.linalg.norm(z[1])
    if mode == 'P':
        X = torch.zeros(D, dtype=torch.complex128); X[0] = 1
    Q = slt.quantities(X.reshape((d,) * m), Y.reshape((d,) * m), m, d, t)
    if mode == 'S0':
        Bx = torch.sqrt(Q['s'][0] * Q['s2'][0])
    else:
        Bx = Q['B']
    return (1 - Bx) / (Q['e'] / t + 1e-12)

def run(m, d, t, mode, nst, seed):
    rng = np.random.default_rng(seed); D = d ** m
    def fg(x):
        p = torch.tensor(x, requires_grad=True); v = ratio_t(p, m, d, t, mode); (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    best = (-1e9, None)
    starts = [rng.standard_normal(4 * D) for _ in range(nst)]
    # structured: 0 vs W (+noise)
    if d == 2:
        for _ in range(2):
            z = np.stack([slt.zeros(m), slt.wst(m)]) + 0.05 * (rng.standard_normal((2, D)) + 1j * rng.standard_normal((2, D)))
            starts.append(np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)]))
    for x0 in starts:
        res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 3000})
        if -res.fun > best[0]: best = (-res.fun, res.x)
    return best

if __name__ == '__main__':
    a = sys.argv
    m, d, t, mode, nst, seed = int(a[1]), int(a[2]), float(eval(a[3])), a[4], int(a[5]), int(a[6])
    v, x = run(m, d, t, mode, nst, seed)
    Wm = (1 - np.sqrt((m + 1) / (2 * m)))
    print(f'mode={mode} m={m} d={d} t={t:.4f}: max ratio {v:.6f}  (need <= 1-t = {1-t:.6f}; W_m value {Wm:.6f})', flush=True)
    np.save(f'best_{mode}_m{m}_d{d}.npy', x.astype(np.float32))
