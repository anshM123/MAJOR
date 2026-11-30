"""Transfer coefficients N(lambda -> lambda'; nu) = <C, sum_l Tr_l^dag P_{lambda'} Tr_l C> for unit C in block (lambda,nu)."""
import numpy as np, sys, itertools
from fractions import Fraction
from symrange_full import Tj, sn_casimirs, MJ
from label_spectrum_lib import blocks

n = int(sys.argv[1])
Bn = blocks(n); Bm = blocks(n - 1)
# projectors at level n-1 per lambda'
lamP = {}
for (lam, cas), V in Bm.items():
    lamP.setdefault(lam, 0)
    lamP[lam] = lamP[lam] + V @ V.T
Ms = [MJ(n, (l,)) for l in range(n)]
for (lam, cas), V in sorted(Bn.items()):
    v = V[:, 0]
    out = []
    for lp, P in sorted(lamP.items()):
        val = sum(float((M @ v) @ P @ (M @ v)) for M in Ms)
        if abs(val) > 1e-10:
            out.append((lp, str(Fraction(val).limit_denominator(10000))))
    print(lam, cas, out)
