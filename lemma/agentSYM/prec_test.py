"""float (A-recursion) vs exact integer route for q at random rank-2 and structured C; measures float error vs n."""
import numpy as np, time, sys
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
        w = np.array([mult(t) for t in B], float); sq = np.sqrt(w)
        Cr = np.array(cre, float) * np.outer(sq, sq)
        t0 = time.time(); F = F_exact_real(cre, n); te = time.time() - t0
        N2 = norm2_exact(cre, None, n)
        for s in (Fr(2, 5), Fr(1, 2)):
            qe = q_from_F(F, n, s) / N2
            qf = q_grad(Cr, n, float(s))[0] / np.vdot(Cr, Cr).real
            print(f"n={n:3d} {name:12s} s={str(s):4s}: exact {float(qe):+.6e}  float {qf:+.6e}  abs err {abs(qf-float(qe)):.1e}  (exact time {te:.1f}s)", flush=True)
