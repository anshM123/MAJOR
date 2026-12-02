"""Test  rho(chi) := [1 - sqrt(s_0(chi))] / sum_j (1 - lambda_max(rho_j))  <=  1 - 1/sqrt2 ?   (s_0 = <chi chi|prod_j P^s_j|chi chi>)
usage: ratio.py m d nstarts"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools
from scipy.optimize import minimize
m, d, ns = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
subs = [S for r in range(m + 1) for S in itertools.combinations(range(m), r)]
def stats(x):
    D = d ** m; c = (x[:D] + 1j * x[D:]); c = c / np.linalg.norm(c); T = c.reshape((d,) * m)
    s0 = 0.0
    for R in subs:
        rest = [j for j in range(m) if j not in R]
        M = np.transpose(T, list(R) + rest).reshape(d ** len(R), -1)
        rho = M @ M.conj().T; s0 += np.real(np.trace(rho @ rho))
    s0 /= 2 ** m
    den = 0.0
    for j in range(m):
        M = np.moveaxis(T, j, 0).reshape(d, -1); den += 1 - np.linalg.eigvalsh(M @ M.conj().T)[-1]
    return s0, den
def f(x):
    s0, den = stats(x); return -(1 - np.sqrt(max(s0, 0))) / max(den, 1e-12)
rng = np.random.default_rng(0); best = (0, None)
from fams import wst, ghz
seeds = [rng.standard_normal(2 * d ** m) for _ in range(ns)]
if d == 2:
    w = wst(m); seeds.append(np.concatenate([w.real, w.imag]) + 0.05 * rng.standard_normal(2 * 2 ** m))
for x0 in seeds:
    r = minimize(f, x0, method='BFGS', options={'maxiter': 3000})
    if -r.fun > best[0]: best = (-r.fun, r.x)
print(f'm={m} d={d}: max ratio {best[0]:.6f}   (W_m value {(1-np.sqrt(.5+.5/m)):.6f}, 1-1/sqrt2 = {1-1/np.sqrt(2):.6f})', flush=True)
