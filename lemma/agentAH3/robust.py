"""Robust adversarial search: random + structured seeds, several fixed angles.
usage: python3 -I robust.py <form: sep|ah> <w> <R> <d> <nrand> <seed> [extra .npy seeds...]
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *
from adv import make_stat, unpack
from adv2 import sep_ratio, Rfun

def ah_ratio(p, n, d, w, tau, Rname, theta, t):
    u0, u1, v0, v1 = unpack(p, n, d, theta)
    lhs, en, DD, _, _ = ah_terms(u0, u1, v0, v1, w)
    return lhs / (tau*Rfun(Rname, u0, u1, v0, v1, t) + en + 1e-12)

def structured(d, n, rng):
    """raw seeds (8 d^n reals) : product frames, GHZ, Bell x spectator, face u1=u0, small perturbations"""
    D = d**n; seeds = []
    def vec(c): return np.concatenate([c.real, c.imag])
    def pack(u0, u1, v0, v1):
        z = np.stack([u0.reshape(-1), u1.reshape(-1), v0.reshape(-1), v1.reshape(-1)])
        return np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)])
    e = np.eye(d)
    def prod(*vs):
        out = vs[0]
        for v in vs[1:]: out = np.kron(out, v)
        return out
    ghz = (prod(e[0], e[0], e[0]) + prod(e[1], e[1], e[1])) / np.sqrt(2)
    bell = (np.kron(e[0], e[0]) + np.kron(e[1], e[1])) / np.sqrt(2)
    psi = (np.kron(e[0], e[1]) + np.kron(e[1], e[0])) / np.sqrt(2)
    for _ in range(3):
        r = lambda: rc(rng, (d,))
        seeds.append(pack(prod(r(), r(), r()), prod(r(), r(), r()), prod(r(), r(), r()), prod(r(), r(), r())))
    seeds.append(pack(ghz, prod(e[0], e[0], e[0]), ghz, prod(e[1], e[1], e[1])))
    seeds.append(pack(np.kron(bell, e[0]), np.kron(psi, e[0]), np.kron(bell, e[1]), np.kron(psi, e[1])))
    seeds.append(pack(np.kron(bell, e[0]), np.kron(bell, e[1]), np.kron(psi, e[0]), np.kron(psi, e[1])))
    seeds.append(pack(prod(e[0], e[0], e[0]), prod(e[1], e[1], e[1]), prod(e[0], e[0], e[0]), prod(e[1], e[1], e[1])))
    seeds.append(pack(ghz, ghz, prod(e[0], e[0], e[0]), ghz + 0.3*prod(e[0], e[1], e[1])))  # face u1=u0
    ent = rc(rng, (d, d)); ent = ent / np.linalg.norm(ent)
    seeds.append(pack(np.kron(ent.reshape(-1), e[0]), np.kron(ent.reshape(-1), e[1]) + 0.2*rc(rng, (d**3,)),
                      prod(e[0], e[0], e[0]), prod(e[0], e[0], e[1])))
    return [s + 0.02*rng.standard_normal(len(s)) for s in seeds]

def run(form, wname, Rname, d, nrand, seed, extra=(), n=3, verbose=True):
    w, tau = make_stat(wname, n); t = tau
    rng = np.random.default_rng(seed); D = d**n
    fun = sep_ratio if form == 'sep' else ah_ratio
    best = (-1, None, None)
    for theta in [None, 0.3, 0.6, 1.0, 1.4]:
        def fg(x):
            p = torch.tensor(x, requires_grad=True)
            r = fun(p, n, d, w, tau, Rname, theta, t); (-r).backward()
            return -r.item(), p.grad.numpy().copy()
        inits = [rng.standard_normal(8*D) for _ in range(nrand)] + structured(d, n, rng) + [np.load(f) for f in extra]
        bt = -1
        for x0 in inits:
            if len(x0) != 8*D: continue
            try:
                res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 3000})
            except Exception:
                continue
            r = -res.fun
            if r > bt: bt = r
            if r > best[0]: best = (r, res.x, theta)
        if verbose: print(f'   theta={theta}: {bt:.10f}', flush=True)
    return best

if __name__ == '__main__':
    form, wname, Rname, d, nrand, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    extra = sys.argv[7:]
    r, x, th = run(form, wname, Rname, d, nrand, seed, extra)
    tag = f'{form}_{wname.replace("/","_")}_{Rname}_d{d}'
    print(f'ROBUST {tag}: max ratio {r:.10f} (theta={th})', flush=True)
    np.save(f'rob_{tag}.npy', x)
