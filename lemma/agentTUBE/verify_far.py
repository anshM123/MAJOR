"""Re-check the cone distance of saved minimisers with many random cone starts (any over-estimate of d
by the default local search would artificially LOWER the reported ratio)."""
import sys, os, glob, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from tube_gen import nearest, apply_W, mu, r

def check(fn, nstarts=60):
    mo = re.match(r'w_(gen|r1)_n(\d+)_sd(\d)_d([\d.]+)\.npz', os.path.basename(fn))
    mode, n, sd, dl = mo.group(1), int(mo.group(2)), int(mo.group(3)), float(mo.group(4))
    z = np.load(fn); C = z['U'] @ z['V'].conj().T; C /= np.linalg.norm(C)
    rng = np.random.default_rng(0)
    if mode == 'gen':
        dims = [3] + [sd] * (n - 1); sites = None; scale = mu(n)
    else:
        dims = [sd] * (n - 1); sites = 'none'; scale = r ** (n - 1)
    d2, cp = nearest(C, dims, None, sweeps=1000, sites=sites)
    best = d2
    for t in range(nstarts):
        a = [(lambda v: v / np.linalg.norm(v))(rng.standard_normal(d) + 1j * rng.standard_normal(d)) for d in dims]
        if mode == 'gen':
            i = t % n
            w = (lambda v: v / np.linalg.norm(v))(rng.standard_normal(3) + 1j * rng.standard_normal(3)) if dims[i] == 3 else None
        else:
            i, w = -1, None
        d2b, _ = nearest(C, dims, (i, w, a), sweeps=1000)
        best = min(best, d2b)
    Rm = np.real(np.vdot(C, apply_W(C, dims))) / scale
    return mode, n, dl, Rm, np.sqrt(d2), np.sqrt(best), (Rm - 1) / best

if __name__ == "__main__":
    fns = sys.argv[1:]
    for fn in fns:
        mode, n, dl, Rm, d0, d1, ratio = check(fn)
        print(f"{os.path.basename(fn)}: R/mu={Rm:.6f} d(default)={d0:.5f} d(multistart)={d1:.5f} ratio={ratio:.5f}", flush=True)
