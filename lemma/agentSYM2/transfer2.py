"""N(lambda->lambda'; nu) with nu in gl3 weights; prints t1 split."""
import numpy as np, sys, pickle
from fractions import Fraction
from symrange_full import MJ
from label_spectrum_lib import blocks, casgl

def nu_of(lam, cas, n):
    l1, l2, l3 = lam; out = []
    for b in range(l2 - l3 + 1):
        for c in range(l1 - l2 + 1):
            a = n - b - c
            nu = (a - l3, b - l2, c - l1)
            if casgl(nu) == cas: out.append(nu)
    assert len(out) == 1, (lam, cas, out)
    return out[0]

if __name__ == "__main__":
    n = int(sys.argv[1])
    Bn = blocks(n); Bm = blocks(n - 1)
    lamP = {}
    for (lam, cas), V in Bm.items():
        lamP[lam] = lamP.get(lam, 0) + V @ V.T
    Ms = [MJ(n, (l,)) for l in range(n)]
    res = {}
    for (lam, cas), V in sorted(Bn.items()):
        v = V[:, 0]; nu = nu_of(lam, cas, n)
        out = {}
        for lp, P in sorted(lamP.items()):
            val = sum(float((M @ v) @ P @ (M @ v)) for M in Ms)
            if abs(val) > 1e-10: out[lp] = Fraction(val).limit_denominator(100000)
        res[(lam, nu)] = out
        print(lam, nu, {k: str(x) for k, x in out.items()})
    pickle.dump(res, open(f'transfer_n{n}.pkl', 'wb'))
