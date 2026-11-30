"""Symmetric range + arbitrary co-range: alternating minimisation from random / structured starts, n = 3..8.
usage: python run_symrange.py n s nstarts"""
import sys, numpy as np
from fractions import Fraction
from sym_core import basis, gamma
from symrange import alternate, min_corange
n = int(sys.argv[1]); s = float(Fraction(sys.argv[2])); NS = int(sys.argv[3])
B = basis(n); D = len(B); pos = {t: i for i, t in enumerate(B)}
rng = np.random.default_rng(n)
def e(t):
    v = np.zeros(D, complex); v[pos[t]] = 1; return v
starts = []
starts.append(('0^n,W', [e((n, 0, 0)), e((n - 1, 1, 0))]))
a, b = n // 3, 2 * n // 3
starts.append((f'D({n},{a}),D({n},{b})', [e((n - a, a, 0)), e((n - b, b, 0))]))
starts.append((f'D({n},{n//2}),D({n},{n//2+1})', [e((n - n // 2, n // 2, 0)), e((n - n // 2 - 1, n // 2 + 1, 0))]))
starts.append(('0^n,1^n', [e((n, 0, 0)), e((0, n, 0))]))
starts.append(('GHZ3', [e((n, 0, 0)) + e((0, n, 0)) + e((0, 0, n)), e((n, 0, 0)) - e((0, n, 0))]))
while len(starts) < NS:
    starts.append(('rand', [rng.standard_normal(D) + 1j * rng.standard_normal(D) for _ in range(2)]))
best = (np.inf, None)
for name, xs in starts:
    lam0 = min_corange(xs, n, s)[0]
    hist, xs2 = alternate(xs, n, s, iters=40)
    print(f"n={n} s={s} start {name:22s}: initial plane {lam0:+.6e}  ->  alternating min {hist[-1]:+.6e} ({len(hist)} its)", flush=True)
    if hist[-1] < best[0]: best = (hist[-1], name, xs2)
gmin = min(float(gamma(n, k, Fraction(sys.argv[2]))) for k in range(n + 1))
print(f"BEST n={n} s={s}: min over symmetric range planes x arbitrary co-range = {best[0]:+.6e} (from {best[1]});  "
      f"bosonic all-rank bound min_k gamma = {gmin:+.6e}")
np.save(f"symrange_best_n{n}_s{sys.argv[2].replace('/','o')}.npy", np.array(best[2]))
