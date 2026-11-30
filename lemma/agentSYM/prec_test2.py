"""long-double route vs exact"""
import numpy as np, sys
from fractions import Fraction as Fr
from sym_core import *
rng = np.random.default_rng(0)
for n in [int(a) for a in sys.argv[1:]]:
    B = basis(n); D = len(B); pos = {t: i for i, t in enumerate(B)}
    tests = {}
    Y = rng.standard_normal((D, 2)); Z = rng.standard_normal((D, 2)); tests['rand'] = Y @ Z.T
    C = np.zeros((D, D)); C[pos[(n, 0, 0)], pos[(n, 0, 0)]] = 1; C[pos[(0, n, 0)], pos[(0, n, 0)]] = -(-1) ** n
    tests['qubitzero'] = C
    C = np.zeros((D, D)); a = pos[(n // 2, n - n // 2, 0)]; C[a, a] = 1; tests['dicke_rank1'] = C
    for name, C in tests.items():
        C = C / np.linalg.norm(C)
        cre, cim = to_unnormalised_int(C, n, 3, bits=50)
        w = np.array([mult(t) for t in B], dtype=np.longdouble); sq = np.sqrt(w)
        Cr = np.array([[np.longdouble(str(x)) for x in row] for row in cre]) * np.outer(sq, sq)
        F = F_exact_real(cre, n); N2 = norm2_exact(cre, None, n)
        for s in (Fr(2, 5), Fr(1, 2)):
            qe = q_from_F(F, n, s) / N2
            ql = q_grad_ld(Cr, n, s)[0] / (Cr ** 2).sum()
            print(f"n={n:3d} {name:12s} s={str(s):4s}: exact {float(qe):+.6e}  longdouble {float(ql):+.6e}  abs err {abs(float(ql-np.longdouble(qe.numerator)/np.longdouble(qe.denominator))):.1e}", flush=True)
