"""Adversarial AH_tw search on one-sided product frames  U = (a0 (x) phi, a1 (x) phi)  (core C = first nc sites),
V = (v0, v1) arbitrary orthonormal on all n sites.  Uses agentOVR/agentTWB code (exact differentiable g).
usage: python3 -I ahs.py n d t nc phimode nrand seed [maxiter]
  nc = 1: one-site core (Theorem 4 of PROOF.md);  nc = 2: two-site core (not covered, for comparison)
  phimode: free | prod (phi = |0..0>)
Prints the max AH excess  -g(A)/(2t) - B_t  found (> 0 would refute AH on the class).
"""
import sys, os, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'agentOVR')); sys.path.insert(0, os.path.join(HERE, '..', 'agentTWB'))
import numpy as np, torch
from scipy.optimize import minimize
import ovr, twb
import s1lib as L

def build(x, n, d, nc, phimode):
    Dc, Dr, D = d ** nc, d ** (n - nc), d ** n
    k = 0
    def take(sz):
        nonlocal k
        z = torch.complex(x[k:k + sz], x[k + sz:k + 2 * sz]); k += 2 * sz; return z
    a0, a1 = take(Dc), take(Dc)
    a0, a1 = twb.orth2(a0, a1)
    if phimode == 'free':
        ph = take(Dr); ph = ph / torch.linalg.norm(ph)
    else:
        ph = torch.zeros(Dr, dtype=torch.complex128); ph[0] = 1
    v0, v1 = take(D), take(D)
    v0, v1 = twb.orth2(v0, v1)
    u0, u1 = torch.kron(a0, ph), torch.kron(a1, ph)
    sh = (d,) * n
    return torch.stack([u0, u1]).reshape((2,) + sh), torch.stack([v0, v1]).reshape((2,) + sh)

def nparams(n, d, nc, phimode):
    Dc, Dr, D = d ** nc, d ** (n - nc), d ** n
    return 2 * (2 * Dc + (Dr if phimode == 'free' else 0) + 2 * D)

STRONG = False   # if True: compare with the single K = {core site} budget term (Theorem 4's strong form)

def excess(x, n, d, t, nc, phimode):
    U, V = build(x, n, d, nc, phimode)
    Q, sU, sV = ovr.law_t(U, V, n)
    if STRONG:   # core site = tensor axis 0 = bit 0 (mask 1)
        return -ovr.gt(ovr.Aop(Q, n, t)) / (2 * t) - torch.sqrt(torch.clamp(sU[1], min=0) * torch.clamp(sV[1], min=0) + 1e-300)
    return -ovr.gt(ovr.Aop(Q, n, t)) / (2 * t) - ovr.Bt(sU, sV, n, t)

def seeds(n, d, nc, phimode, rng, nrand):
    """structured starts: half-spectator, W/GHZ/Bell spectators, entangled-across-cut V."""
    P = nparams(n, d, nc, phimode); out = [('rand%d' % i, rng.standard_normal(P)) for i in range(nrand)]
    Dc, Dr, D = d ** nc, d ** (n - nc), d ** n
    m = n - nc
    specs = {'0': L.zeros(m, d), 'W': L.wst(m, d), 'G': L.ghz(m, d)}
    if m >= 2: specs['B'] = L.bellprod(m, d, 1)
    e = np.eye(Dc)
    for nm0, c0 in specs.items():
        for nm1, c1 in specs.items():
            v0 = np.kron(e[0], c0); v1 = np.kron(e[1], c1)
            for s in range(2):
                parts = [e[0], e[1]] + ([specs['0']] if phimode == 'free' else []) + [v0, v1]
                z = []
                for p in parts:
                    p = np.asarray(p, dtype=complex) + 0.05 * (s + 1) * (rng.standard_normal(p.shape) + 1j * rng.standard_normal(p.shape))
                    z.append(np.concatenate([p.real, p.imag]))
                out.append(('hs_%s%s~%d' % (nm0, nm1, s), np.concatenate(z)))
    # V entangled across the core cut: v_l = (|0> chi_l0 + |1> chi_l1)
    for i in range(nrand):
        z = []
        parts = [e[0], e[1]] + ([specs['0']] if phimode == 'free' else [])
        V0 = np.kron(e[0], specs['W']) + np.kron(e[1], specs['0']) * 0.7
        V1 = np.kron(e[1], specs['W']) - np.kron(e[0], specs['0']) * 0.4
        for p in parts + [V0, V1]:
            p = np.asarray(p, dtype=complex) + 0.2 * (rng.standard_normal(p.shape) + 1j * rng.standard_normal(p.shape))
            z.append(np.concatenate([p.real, p.imag]))
        out.append(('ent%d' % i, np.concatenate(z)))
    return out

def run(n, d, t, nc, phimode, nrand, seed, maxiter=300):
    rng = np.random.default_rng(seed)
    def fg(x):
        p = torch.tensor(x, requires_grad=True)
        v = excess(p, n, d, t, nc, phimode); (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    best = (-1e9, None, None); res = []; t0 = time.time()
    for nm, x0 in seeds(n, d, nc, phimode, rng, nrand):
        try:
            r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        except Exception:
            continue
        res.append((nm, -r.fun))
        if -r.fun > best[0]: best = (-r.fun, r.x, nm)
    top = sorted(res, key=lambda a: -a[1])[:3]
    print(f'AHS{"-strong" if STRONG else ""} n={n} d={d} t={t:.4f} core={nc} phi={phimode}: max AH excess {best[0]:+.3e} (from {best[2]}); top3 '
          f'{[(a, float("%.3g" % b)) for a, b in top]}; {len(res)} starts {time.time()-t0:.0f}s', flush=True)
    return best

if __name__ == '__main__':
    a = sys.argv
    n, d, t, nc, pm, nr, sd = int(a[1]), int(a[2]), float(eval(a[3])), int(a[4]), a[5], int(a[6]), int(a[7])
    mi = int(a[8]) if len(a) > 8 else 300
    if 'strong' in a[9:]:
        STRONG = True
    b = run(n, d, t, nc, pm, nr, sd, mi)
    if b[0] > 1e-7: np.save(os.path.join(HERE, f'cx_AHS_n{n}_d{d}_c{nc}_{pm}.npy'), b[1])
