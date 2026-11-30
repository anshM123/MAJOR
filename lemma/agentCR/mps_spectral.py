"""Transfer-operator form of the growth rate (numerical, floating point).

For a translation-invariant MPS z_n(i_1..i_n) = Tr(A_{i_1}...A_{i_n}) (A_i complex D x D),
    Delta(z_n)/4 = Tr E_A^n,   eps(z_n)/4 = Tr E_B^n    (crlib.transfer; checked in check_lib.py),
so  limsup_n |r(z_n)|^{1/n} = rho(E_B)/rho(E_A)  whenever Tr E_A^n ~ rho(E_A)^n, and in any case
    gamma := lim Gamma_n^{1/n} >= rho(E_B)/rho(E_A)       (CR.md, Proposition 3).
EP for every n forces rho(E_B) <= rho(E_A) for every D and every A. This script maximises
s(A) = rho(E_B)/rho(E_A) by L-BFGS on log s with finite-difference gradients, from random complex starts and from
starts near real tensors (s = 1 exactly there) and near isotropic product tensors.

usage: python mps_spectral.py D starts seed [maxiter]
"""
import sys
import time
import numpy as np
from scipy.optimize import minimize
from crlib import transfer, two_replica_ops

D = int(sys.argv[1]); starts = int(sys.argv[2]); seed = int(sys.argv[3])
MAXIT = int(sys.argv[4]) if len(sys.argv) > 4 else 400
rng = np.random.default_rng(seed)
A1, B1 = two_replica_ops()
P = 3 * D * D


def unpack(x):
    return (x[:P] + 1j * x[P:]).reshape(3, D, D)


def spec(As):
    EA, EB = transfer(As, A1), transfer(As, B1)
    ea = np.linalg.eigvals(EA); eb = np.linalg.eigvals(EB)
    return np.abs(ea).max(), np.abs(eb).max(), ea, eb


def f(x):
    ra, rb, _, _ = spec(unpack(x))
    return -np.log(rb / ra)


def fgrad(x, h=1e-6):
    f0 = f(x)
    g = np.zeros_like(x)
    for k in range(len(x)):
        e = np.zeros_like(x); e[k] = h
        g[k] = (f(x + e) - f(x - e)) / (2 * h)
    return f0, g


def start(kind):
    if kind == 'rand':
        x = rng.normal(size=2 * P)
    elif kind == 'near_real':
        x = np.concatenate([rng.normal(size=P), 0.2 * rng.normal(size=P)])
    else:  # near an isotropic product: A_i = w_i * I + noise, w isotropic
        w = np.array([1, 1j, 0]) / np.sqrt(2)
        As = np.einsum('i,ab->iab', w, np.eye(D)) + 0.2 * (rng.normal(size=(3, D, D)) + 1j * rng.normal(size=(3, D, D)))
        x = np.concatenate([As.real.reshape(-1), As.imag.reshape(-1)])
    return x / np.linalg.norm(x)


t0 = time.time()
print(f'D={D} starts={starts} seed={seed}', flush=True)
for kind in ('rand', 'near_real', 'near_iso'):
    best, vals = 0, []
    for k in range(starts):
        x0 = start(kind)
        s0 = np.exp(-f(x0))
        res = minimize(fgrad, x0, jac=True, method='L-BFGS-B', options={'maxiter': MAXIT, 'gtol': 1e-9})
        s = np.exp(-res.fun)
        vals.append((s0, s))
        if s > best:
            best, bx = s, res.x
    ra, rb, ea, eb = spec(unpack(bx))
    print(f'  {kind:9s}: max rho(E_B)/rho(E_A) = {best:.10f}   start->end values: '
          + ', '.join(f'{a:.3f}->{b:.6f}' for a, b in vals) + f'   [{time.time() - t0:.0f}s]', flush=True)
