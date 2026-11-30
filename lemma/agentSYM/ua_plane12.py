"""Cross-check with UA: span{D(12,4), D(12,8)} (qubit letters), min over ALL co-ranges via the Young reduction
(independent of UA's letter-2 decoupling code).  UA reports 0.0165 at s = 2/5.  Also the bosonic (symmetric co-range) value."""
import sys, numpy as np
from sym_core import basis
from symrange import min_corange
n = int(sys.argv[1]); a, b = int(sys.argv[2]), int(sys.argv[3])
B = basis(n); pos = {t: i for i, t in enumerate(B)}; D = len(B)
x1 = np.zeros(D, complex); x1[pos[(n - a, a, 0)]] = 1
x2 = np.zeros(D, complex); x2[pos[(n - b, b, 0)]] = 1
for s in (0.4, 0.5):
    lam, v, bl = min_corange([x1, x2], n, s)
    print(f"n={n} span(D({n},{a}),D({n},{b})) s={s}: min over all co-ranges (Young blocks {bl}) = {lam:.6e}", flush=True)
