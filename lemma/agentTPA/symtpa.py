"""agentTPA: (P1) on permutation-symmetric TPA quadruples at large m (qubits, Dicke basis; reuses agentO1/symo1.SymO1,
which is checked there against the full computation).  phi0 = |0>^m, chi0 = (cos th|0> + sin th|1>)^m, phi1, chi1 free
symmetric.  P1 gap = |Z| - B' - sqrt(e00 e11),  B' = sum_k C(m,k) beta^k sqrt(piU_k piV_k).
usage: python3 -I symtpa.py m t nrand seed [real]"""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'agentO1'))
import numpy as np, torch
from math import comb
from scipy.optimize import minimize
from symo1 import SymO1, dicke_vec
torch.set_default_dtype(torch.float64)


def coh(m, th):
    return torch.stack([np.sqrt(comb(m, k)) * torch.cos(th) ** (m - k) * torch.sin(th) ** k for k in range(m + 1)]).to(torch.complex128)


def p1gap(Q, x, m, t, real):
    th = x[0]
    if real:
        z = x[1:].reshape(2, m + 1).to(torch.complex128)
    else:
        z = torch.complex(x[1:1 + 2 * (m + 1)], x[1 + 2 * (m + 1):]).reshape(2, m + 1)
    p1 = z[0] / torch.linalg.norm(z[0]); c1 = z[1] / torch.linalg.norm(z[1])
    p0 = torch.zeros(m + 1, dtype=torch.complex128); p0[0] = 1
    c0 = coh(m, th)
    q = Q.quantities(p0, p1, c0, c1)
    beta = max(2 * t - 1, 0.0)
    wb = torch.tensor([float(comb(m, k)) * beta ** k for k in range(m + 1)])
    Bp = (wb * torch.sqrt(torch.clamp(q['piU'], min=0) * torch.clamp(q['piV'], min=0) + 1e-300)).sum()
    ee = torch.sqrt(torch.clamp(q['e']['00'], min=0) * torch.clamp(q['e']['11'], min=0) + 1e-300)
    return q['Z'].abs() - Bp - ee


def run(m, t, nrand, seed, real=0, maxiter=1000):
    rng = np.random.default_rng(seed); Q = SymO1(m, t)
    n = 1 + (2 if real else 4) * (m + 1)
    def fg(x):
        p = torch.tensor(x, requires_grad=True); v = p1gap(Q, p, m, t, real); (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    best = (-1e9, None); t0 = time.time()
    for i in range(nrand):
        x0 = rng.standard_normal(n); x0[0] = rng.uniform(0, 1.5)
        r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        if -r.fun > best[0]: best = (-r.fun, r.x)
    print(f'SYMTPA m={m} t={t:.4f} real={real}: max P1 gap {best[0]:+.4e} theta={best[1][0] % np.pi:.3f} ({nrand} starts, {time.time()-t0:.0f}s)', flush=True)
    return best


if __name__ == '__main__':
    a = sys.argv
    m, t, nr, sd = int(a[1]), float(eval(a[2])), int(a[3]), int(a[4]); real = int(a[5]) if len(a) > 5 else 0
    b = run(m, t, nr, sd, real)
    if b[0] > 1e-7:
        np.save(os.path.join(HERE, f'symcx_m{m}_t{t:.3f}.npy'), b[1])
