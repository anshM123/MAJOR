"""min over ALL co-ranges (Young reduction) for the bosonic rank-2 minimiser plane span{|0^n>, W_n}, compared with the
bosonic (symmetric co-range) value lambda_min(M_n)(1-s)^(n-2)."""
import sys, numpy as np
from sym_core import basis
from symrange import min_corange
for n in [int(a) for a in sys.argv[1:]]:
    B = basis(n); pos = {t: i for i, t in enumerate(B)}; D = len(B)
    x1 = np.zeros(D, complex); x1[pos[(n, 0, 0)]] = 1; x2 = np.zeros(D, complex); x2[pos[(n - 1, 1, 0)]] = 1
    s = 0.4
    lam = min_corange([x1, x2], n, s)[0]
    M = np.array([[(1 - s) ** 2, -s * (1 - s)], [-s * (1 - s), ((1 - s) ** 2 + (n - 1) * (1 + s * s)) / n]])
    print(f"n={n} s=0.4 span(0^n,W): min over all co-ranges = {lam:.8e};  bosonic formula = {np.linalg.eigvalsh(M)[0]*(1-s)**(n-2):.8e}", flush=True)
