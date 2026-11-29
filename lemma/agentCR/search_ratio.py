"""Adversarial search for sup |r(z)| over unit complex z in (C^3)^{(x)n} (numerical, L-BFGS, floating point).

usage: python search_ratio.py n starts seed [lam] [modes, comma-separated]
For each sign s = +1, -1 maximise s * r(z) from random starts:
  'free'  : Gaussian complex start, no constraint;
  'near'  : product of random one-copy vectors + 0.3 noise (near the product zeros);
  'thick' : maximise s * r - lam * sum_s ||rho_s - I/3||^2 (penalty toward maximally mixed one-copy marginals),
            continuation lam, 10 lam, 100 lam, 1000 lam;
  'bal'   : the same with the strong-balance penalty sum_s ||rho_s - I/3||^2 + ||Tr_{s^c} z z^T||^2; at zero penalty
            z = (u + iv)/sqrt2 spans a real plane with balanced range (every one-copy compression scalar), the class
            of Corollary F and of real-balanced-reduction/.
Prints the best value of s*r per mode, and for the thick mode also the residual penalty.
EP_n implies |r| <= 1 for every z (see CR.md, Section 1), so any value above 1 + 1e-9 would refute EP_n."""
import sys
import time
import numpy as np
from scipy.optimize import minimize
from crlib import Forms

n = int(sys.argv[1]); starts = int(sys.argv[2]); seed = int(sys.argv[3])
lam = float(sys.argv[4]) if len(sys.argv) > 4 else 2.0
MODES = sys.argv[5].split(',') if len(sys.argv) > 5 else ['free', 'near', 'thick', 'bal']
rng = np.random.default_rng(seed)
fo = Forms(n)
N = 3 ** n


def marg_pen(z, grad=False, sym=False):
    """sum_s ||rho_s - Tr/3||^2  (+ ||sigma_s||^2, sigma_s = Tr_{s^c} z z^T, if sym: strong balance)."""
    T = z.reshape([3] * n)
    pen = 0.0
    g = np.zeros(N, complex)
    for s in range(n):
        Z = np.moveaxis(T, s, 0).reshape(3, -1)
        rho = Z @ Z.conj().T
        Dm = rho - np.trace(rho).real * np.eye(3) / 3
        pen += np.vdot(Dm, Dm).real
        G = 4 * (Dm @ Z) if grad else None   # d||rho - tr/3||^2 (tracefree part is orthogonal to I)
        if sym:
            S = Z @ Z.T
            pen += np.vdot(S, S).real
            if grad:
                G = G + 4 * (S @ Z.conj())
        if grad:
            g += np.moveaxis(G.reshape([3] + [3] * (n - 1)), 0, s).reshape(-1)
    return pen, g


def obj(x, s, mode, lam=lam):
    z = x[:N] + 1j * x[N:]
    nz = np.vdot(z, z).real
    fa, fb, ga, gb = fo.values(z, grad=True)
    r = fb / fa
    G = (gb * fa - ga * fb) / fa ** 2
    val = -s * r
    gr = -s * G
    if mode in ('thick', 'bal'):
        p, gp = marg_pen(z / np.sqrt(nz), grad=True, sym=(mode == 'bal'))
        # penalty on the normalised vector: d/dz of p(z/|z|)
        zz = z / np.sqrt(nz)
        gp = (gp - np.vdot(zz, gp).real * zz * 1.0) / np.sqrt(nz)
        val += lam * p
        gr = gr + lam * gp
    return val, np.concatenate([gr.real, gr.imag])


def start(mode):
    if mode == 'near':
        v = np.ones(1, complex)
        for _ in range(n):
            w = rng.normal(size=3) + 1j * rng.normal(size=3)
            v = np.kron(v, w / np.linalg.norm(w))
        z = v + 0.3 * (rng.normal(size=N) + 1j * rng.normal(size=N)) / np.sqrt(N)
    else:
        z = rng.normal(size=N) + 1j * rng.normal(size=N)
    z /= np.linalg.norm(z)
    return np.concatenate([z.real, z.imag])


t0 = time.time()
print(f'n={n} starts={starts} seed={seed} lam={lam}', flush=True)
for s in (+1, -1):
    for mode in MODES:
        best, bestpen, vals = -np.inf, None, []
        for k in range(starts):
            x = start(mode)
            lams = [lam, 10 * lam, 100 * lam, 1000 * lam] if mode in ('thick', 'bal') else [lam]
            for lm in lams:
                res = minimize(obj, x, args=(s, mode, lm), jac=True, method='L-BFGS-B',
                               options={'maxiter': 3000, 'gtol': 1e-11, 'ftol': 1e-15})
                x = res.x
            z = res.x[:N] + 1j * res.x[N:]
            z /= np.linalg.norm(z)
            r = fo.ratio(z)
            pen = marg_pen(z, sym=(mode == 'bal'))[0]
            vals.append(s * r)
            if s * r > best:
                best, bestpen = s * r, pen
        print(f'  sign {s:+d} {mode:5s}: max s*r = {best:.12f}  (penalty at best {bestpen:.2e}); '
              f'spread of run values: min {min(vals):.6f}, median {np.median(vals):.6f}   [{time.time() - t0:.0f}s]', flush=True)
