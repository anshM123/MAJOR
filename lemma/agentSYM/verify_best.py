"""Exact verification of optimiser minimisers: round C (normalised basis) to Gaussian-integer coefficients in the
unnormalised Dicke basis (2^-bits relative), then q and ||C||^2 exactly (integer arithmetic).  Also reports the float
value and the long-double value at the rounded point.  usage: python verify_best.py file1.npy ..."""
import sys, re, numpy as np
from fractions import Fraction as Fr
from sym_core import *
for fn in sys.argv[1:]:
    m = re.search(r'_n(\d+)_s(\d+)o(\d+)_d(\d)', fn)
    n, s, d = int(m.group(1)), Fr(int(m.group(2)), int(m.group(3))), int(m.group(4))
    C = np.load(fn)
    # keep rank 2 EXACTLY: round the factors u = U S^1/2 / sqrt(mult), v = V S^1/2 / sqrt(mult) to Gaussian integers
    U, S, Vh = np.linalg.svd(C); U = U[:, :2] * np.sqrt(S[:2]); V = Vh[:2].conj().T * np.sqrt(S[:2])
    w0 = np.sqrt(np.array([mult(t) for t in basis(n, d)], float))
    def gi(M):
        M = M / w0[:, None]; e = 48 - int(np.ceil(np.log2(np.abs(M).max())))
        return (np.vectorize(lambda x: int(round(x)), otypes=[object])(M.real * 2.0 ** e),
                np.vectorize(lambda x: int(round(x)), otypes=[object])(M.imag * 2.0 ** e))
    ur, ui = gi(U); vr, vi = gi(V)
    # c = u v^dag = (ur + i ui)(vr - i vi)^T
    cre = ur.dot(vr.T) + ui.dot(vi.T); cim = ui.dot(vr.T) - ur.dot(vi.T)
    qe, F = q_exact_real_imag(cre, cim, n, s, d)
    N2 = norm2_exact(cre, cim, n, d)
    r = qe / N2
    w = np.array([mult(t) for t in basis(n, d)], float); sq = np.sqrt(w)
    Cr = (np.array(cre, float) + 1j * (np.array(cim, float) if cim is not None else 0)) * np.outer(sq, sq)
    qf = q_grad(Cr, n, float(s), d)[0] / np.vdot(Cr, Cr).real
    print(f"{fn}: n={n} s={s}: EXACT q/||C||^2 at rounded rank-2 point = {float(r):+.6e} (sign {'+' if r > 0 else ('0' if r == 0 else '-')});"
          f" float at same point {qf:+.3e}", flush=True)
